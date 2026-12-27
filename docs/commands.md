# Commands, options and output columns

Every command follows the same pattern:

```
immunediscover <group> <command> [options] <input files> <output file>
```

`--help` after any command lists its options with an example. Tables are tab-separated; `.gz` output is compressed.

Contents: [preprocess demultiplex](#preprocess-demultiplex) ·
[search exact](#search-exact) · [search heptamer](#search-heptamer) ·
[search genome](#search-genome) · [search nearest](#search-nearest) ·
[discover alleles](#discover-alleles) ·
[discover dgenes](#discover-dgenes) ·
[analyze chimera](#analyze-chimera) ·
[analyze genotype](#analyze-genotype) ·
[analyze haplotypes](#analyze-haplotypes) · [table](#table) ·
[fasta](#fasta) · [serve](#serve) · [completions](#completions)

## Options of every command

| Option | Default | What it is for |
|---|---|---|
| `--log <FILE>` | `immunediscover.log` in the folder the command is run from | Where the log of the run is kept. It is none of the files the command reads or writes ([below](#the-log-of-what-was-run)). |
| `--no-log` | off | Keep no log of this run. |
| `--no-plot` | off | Do not show the charts on the screen. Their numbers still go to the log. |
| `--again` | off | Compute the result even when it is already there ([below](#a-result-that-is-already-there)). |
| `--color <WHEN>` | auto | `auto`, `always` or `never`. With `auto`, warnings, errors, charts and the help are coloured on a terminal and plain in a file or a pipe. Setting the variable `NO_COLOR` also switches colour off. |
| `-h`, `--help` | | The options of the command with an example. `-h` is the short form. |

### The same option in several commands

An option name means the same in every command that has it and takes
the same values. Its default can differ, because the commands look at
different things:

| Option | Default | Why |
|---|---|---|
| `-i`, `--min-identity` | 0.9 in `preprocess merge-pairs` | The two reads of a pair are copies of one fragment and differ only by errors of the sequencer. |
| | 0.9 in `search nearest` | A read is compared with the allele alone; lower values find more distant reads and take longer. |
| | 0.8 in `search genome` | A candidate the genome does not hold must still find its nearest relative there: one difference per five bases. |
| | 0.7 in `discover alleles` | A read is compared with an allele and its flanks, and the reads of a new allele must reach the allele they are nearest to in order to be counted at all; [why it can be raised](discover-alleles.md#all-options). |
| `-c`, `--min-count` | 5 in `search exact`, `analyze genotype` and `discover alleles` | The same, so that the alleles a donor is said to carry are counted by the same rule as the new sequences. |
| | 1 in `search heptamer` | Rare ends are removed by their share among the ends of the same allele (`--min-ratio-within-allele`), not by a number of reads. |

### Charts

Four commands end a step with a chart, so that what stands out is seen
at once. On a terminal the bars are drawn; in a file or a pipe the same
numbers are written as plain lines, and the log always has them.

| Command | Chart | What to look for |
|---|---|---|
| `preprocess merge-pairs` | what became of the read pairs; lengths of the merged reads | Most pairs should merge, and the lengths should be those of your amplicons. The reasons for pairs that were not merged are [explained here](merge-pairs.md#reading-the-report). |
| `preprocess demultiplex` | reads per donor, most reads first | Donors marked `low` have less than a tenth of the usual number of reads: the well probably failed, and its results will be weak. |
| `search exact` | reads per gene, all donors together, and in how many donors the gene was found | All genes should amplify about alike. A gene far below the others points to its primers; a gene missing in a few donors may be deleted in them. |
| `discover alleles` | sequences left after each threshold, in the order the thresholds are applied | Which setting removes how many candidates. A threshold that removes nearly everything is the one to reconsider. |

```
Reads per gene, all donors together (25 genes, 41,410 reads)
  IGHD1-1   █████████████████████████████▎           1,392  in 47 of 48 donors
  IGHD1-8   ███████████████████████████████████████  1,859  in 48 of 48 donors
  IGHD1-15  ███████████████████████████▌             1,311  in 43 of 48 donors
  ...
```

### The log of what was run

Every run adds to one file in the folder it was started from. The file
holds what is needed to see later what was done and to do it again:

```
2026-11-30 21:45:02 [4711] $ immunediscover search exact demux.tsv.gz IGHV.fasta exact.tsv -g V
2026-11-30 21:45:02 [4711]   version 0.18.0, in /data/plate1
2026-11-30 21:45:02 [4711]   Counting the alleles of IGHV.fasta that lie unchanged in the reads of demux.tsv.gz
2026-11-30 21:45:02 [4711]   Reading demux.tsv.gz.
2026-11-30 21:45:31 [4711] ! 2 of 94 wells have too few reads to say what one copy of a gene gives there (reads of fewer than 3 genes, or fewer than 5 reads for one copy of every gene). Their rows have no `copies` and no `evidence`.
2026-11-30 21:46:40 [4711] = finished in 1 min 38 s
```

| Mark | The line is |
|---|---|
| `$` | the command, written so that it can be pasted into a shell, under the name the program was started with (`immunediscover-rs` where the installer gave it that name) |
| (none) | a message of the run |
| `!` | a warning |
| `E` | the error a run stopped on |
| `=` | the end: `finished in ...`, `failed after ...`, or `stopped printing after ...: the output was read no further` for a command that printed its result until nobody read it any more (`fasta add-hash ... \| head -1`) |

Each line starts with the time and the number of the process, so runs
working in the same folder at the same time can be told apart. A command
without an end line was interrupted. Asking for help, or a command line
that is refused (an unknown option, a missing file name, a value that is
not allowed), is not a run and is not logged. Settings that contradict
each other are found as the run starts: the log has that run and its
error.

The log is a file of its own. A run is refused, before it reads or
computes anything, when `--log` names a file that is also given to the
command, a file the command writes (`preprocess demultiplex ... demux.tsv`
writes the table `demux.tsv.wells.tsv`, and `search exact ... exact.tsv` writes
`exact.tsv.gz`, so the log of these runs needs another name), the record
of the run, the name a result has while it is written (`.part`, see
below), or the lock of a result (`.lock`, see below). A file named with `--log` that is there already and holds
something else than a log of immunediscover is refused as well: the
lines of the log would be added to it. A log file that is not there yet
is created when the command has named the files it reads and writes, so
a run that is refused for its log leaves no file behind.

```
# all commands that were run in this folder
grep '] \$ ' immunediscover.log

# everything one run said
grep '\[4711\]' immunediscover.log
```

### A result that is already there

A command that writes a result keeps a record of the run beside it:
`exact.tsv.run.tsv` beside the result that was named `exact.tsv`. A
result that is always written compressed is named without `.gz`:
`exact.tsv` and `exact.tsv.gz` are one result, written to
`exact.tsv.gz`, with one record, `exact.tsv.run.tsv`, and the same files
beside it. Run the same command again, and it computes nothing:

```
$ immunediscover search exact demux.tsv.gz IGHV.fasta exact.tsv -g V
exact.tsv.gz is already there: the same command was run on the same
files before, and what it wrote has not changed since (exact.tsv.run.tsv).
Nothing was computed. To compute it anew, add --again
```

The result counts as already there when all of this holds:

- the record was written by the same build of the program: the same
  version built from the same sources (`--version` shows the build, a
  fingerprint of the sources);
- it was written by a run in the same folder (the record names its files
  from the folder the command was run in; a folder of results that is
  moved as a whole keeps its records);
- the command and its settings are the same (`--log`, `--no-log`,
  `--no-plot` and `--color` are no settings: they leave the result as it
  is). A file is the same however it is named: `./demux.tsv.gz` and
  `demux.tsv.gz` are one file, and `exact.tsv` and `exact.tsv.gz` one
  result;
- every file the command reads is in the record and holds the same bytes
  as then;
- every file the command wrote is still there and holds the same bytes.

If one of them does not hold, the command says which and computes anew.
A file under the name of the record that is no record of immunediscover
(a table of your own called `exact.tsv.run.tsv`) is not written over:
the run is refused before it reads anything, and says so. Move the file
away, or give the result another name.
So a step of an analysis can be repeated without thought: what is done is
not done twice, and what has changed is done again. A run that reads
standard input (`search genome ... -`), or anything else that cannot be
read a second time (a pipe), is never already there.

#### What a run read and wrote

The record lists what the run itself did, not what file names suggest:

- **read**: every file the command was given to read and every file it
  opened while it worked, the genome of `search genome` among them, with
  the size and the checksum the file had when the run read it. A value
  of an option that happens to be the name of a file is no input unless
  the command reads it. When a file the command read is changed or
  replaced while the run works, the record cannot say which content the
  result was computed from: the run says so and leaves no record.
- **wrote**: every file the command wrote for its result, whatever its
  name: `demux.tsv.gz` and its index, the table of the wells
  `demux.tsv.wells.tsv`, the reads without a donor, the files per donor
  of `--split`, the tables `discover
  alleles` writes beside its result. A file of yours that lies beside a
  result, under a name like its own, is none of them.

The files of the work folder (`.immunediscover/`: the stored flanks, the
work files of the aligner) are no results and are in no record. What a
command takes from elsewhere is not in the record either: a genome that
`search genome` reads from a server, or the version of BLAST. Use
`--again` when that has changed.

#### When the results are put in place

A command writes every file of its result under another name first: the
name followed by `.part` (`exact.tsv.gz.part`). The earlier result stays
as it was while the new one is written. Only when the whole command has
ended well are its results put in place, all of them in one step:

1. the record of the earlier run of the result is replaced by one that
   says that files are being put in place and lists those of both runs;
2. every new file takes its name, over the file of that name;
3. the files the earlier record lists as written that this run did not
   write again are removed, as long as they hold the bytes the record has
   for them and are files of this result: the result itself, a file
   named after it (whose name begins with the name of the result,
   without `.gz` and the ending before it, and a dot:
   `demux.tsv.unassigned.fastq.gz`, `found.unfiltered.tsv.gz` beside
   `found.tsv`), or a file in its folder (`demux.tsv.split/`). They belonged to the result that has
   been replaced (the reads without a donor that an earlier `preprocess
   demultiplex` wrote, when the new run is given `--no-unassigned`). A
   file of that list that has changed since is left as it is, and the
   run names it; so is one the earlier run wrote under a name of its own
   (`--spill-output spill.tsv`), which may be the result of another run
   by now;
4. the record of the new run takes the place of the one of step 1.

A run that is killed in the middle of these steps leaves the record of
step 1 (it has a row `placing`). The result is then not taken for done:
the same command computes it anew, and removes what step 3 had not come
to.

A run that ends well without writing a result leaves no record: the
earlier result of that name is replaced by nothing, as in step 3.
(`discover dgenes` is no such run: when it cannot learn its model it
stops with an error, and when it finds no D gene it writes a table with
its header and no rows.)

A run that stops on an error, at whatever point, removes the `.part`
files it wrote, and nothing else: the earlier result and its record stay
exactly as they were, and the earlier run is still the one whose result
is there. A run that was killed leaves its `.part` files behind; the next
run writes over them, and no command takes a `.part` file for a result.

#### One run at a time on a result

Two runs that write the same result at once would write the same files.
A run therefore holds the lock of every result it writes, for as long as
it lasts: a small file beside the result, named after it with `.lock`
added (`exact.tsv.gz.lock`), whose first line says that it is a lock of
immunediscover, whose second holds the number of the process, and which is
locked by the operating system. A result given under the name of a link
has its lock beside the file the link leads to. The lock is
taken when the command has named its files, before anything is read,
removed or written, and removed when the run ends, however it ends. A
second run on the same result is refused before it touches anything:

```
error: exact.tsv.gz: another run of immunediscover (process 4711) is
writing this result now, and holds its lock exact.tsv.gz.lock. Wait until
that run has ended, and run the command again; if no such run is going
on, remove exact.tsv.gz.lock
```

The system takes the lock back when a run ends in any way. The file that
a killed run leaves behind is locked by nobody, and the next run takes it
over. This holds between users, containers and computers on a shared
disk, as far as the disk passes locks on. On a file system that knows no
locks at all the file alone is the lock: the one of a killed run is then
to be removed by hand, as the message says. A file under the name of a
lock that does not begin with that first line is no lock, also when it
holds nothing but a number (as the locks of versions before 0.18.0 did):
it is left as it is, and the run is refused.

#### Records of other runs

Only a record that this build wrote, for a run in this folder, is used to
remove files. A record of another build, or one written by version 0.12.0
or earlier (whose records listed every file whose name began with the
name of the result, the reads of a plate among them), is the record of
another run: the command computes anew, the record of the new run takes
its place, and no file is removed because it is listed there. Files of
such an earlier run that the new run does not write again are left as
they are; the command names those that another build wrote for a run in
this folder, because beside the new result they look like a part of it.

The record is a small table that can be read like any other:

| Column | What it holds |
|---|---|
| `what` | `layout` (how the record is laid out), `program`, `folder`, `command`, `placing` (only in the record of a run that was stopped while it put its files in place), `read` (a file the command read) or `wrote` (a file it wrote). |
| `value` | The layout of the record, the program with its version and build, the folder the command was run in seen from the record, the command with its settings, or the name of the file. |
| `md5` | The MD5 checksum of the file, as `md5sum` prints it; empty for standard input and for what is no ordinary file (a pipe). |
| `bytes` | The size of the file; empty where `md5` is. |

The commands with a record are those that take time: `preprocess`,
`search`, `discover`, `analyze haplotypes`, `analyze genotype`,
`analyze chimera`, `table exclude`, `table collect`, `fasta merge` and
`fasta regions`. The other `table` commands keep no record, but they too
put their result in place only when they have ended well.

---

## Columns of the result tables

The four commands that report sequences per donor (`search exact`,
`search heptamer`, `discover alleles`, `discover dgenes`) write tables
built the same way: the same column has the same name and the same
meaning in each, and is computed by the same code.
[Columns of the result tables](columns.md) defines them once; the
sections below say which a command has and describe the columns that are
its own.

---

## preprocess merge-pairs

Joins the two reads of each pair of a paired-end run into one read that
covers the whole fragment. The settings, their defaults and the
qualities of the merged bases are those of `usearch -fastq_mergepairs`.
The overlap of a pair is chosen in another way: every way of laying the
two reads on each other is counted, and a pair is merged when exactly
one way keeps the limits and left out when more than one does. An
unread base (N) is neither a difference nor a shared base.
[Merging read pairs](merge-pairs.md) explains the steps, the report and
the settings.

```
immunediscover preprocess merge-pairs plate_R1.fastq.gz plate_R2.fastq.gz plate.fastq.gz
```

The two inputs are the FASTQ files with the first (R1) and the second
(R2) reads, the same pairs in the same order. The ending of the output
name decides what is written: `.fastq` (or `.fq`) keeps the qualities,
`.fasta` (or `.fa`, `.fna`) holds the sequences alone; with `.gz` the
file is compressed.

| Option | Default | What it is for |
|---|---|---|
| `--tail-quality` | 2 | Bases of this quality or lower at the end of a read are its unread tail. |
| `--min-tail` | 5 | A tail is cut off when it has at least this many bases. |
| `-l`, `--min-length` | 64 | A pair is left out when one of its reads is shorter than this after its tail is cut off. |
| `--max-reads` | 0 (all) | Use only the first pairs. For quick tests. |
| `--min-overlap` | 16 | Smallest number of bases the two reads must share. A shorter overlap is no way of merging the pair, also where the reads [fit in more than one way](merge-pairs.md#pairs-that-fit-in-more-than-one-way). At least 6; a value that two unrelated reads keep by chance with the other limits is refused, and the message names the smallest that is not ([limits that chance keeps](merge-pairs.md#limits-that-chance-keeps)). |
| `-i`, `--min-identity` | 0.9 | Smallest share of the overlap on which the two reads must agree: 0.8 merges pairs that agree on 80 % of it. A share that two unrelated reads keep by chance is refused (below 0.69 with the shortest overlap of 16), and the message names the lowest that is accepted. |
| `--max-differences` | none | Largest number of bases on which the two reads may differ in the overlap, whatever its length. With it a pair must keep this limit and `--min-identity`. To set the limits of usearch, give 5. |
| `--discard-staggered` | off | Leave out pairs in which a read runs past the start of the other (fragments shorter than a read). Without it such pairs are merged and the ends that stick out are left out. |
| `--min-merged-length` | none | Leave out merged reads shorter than this. |
| `--max-merged-length` | none | Leave out merged reads longer than this. |
| `--min-quality` | none | Leave out merged reads that hold a base below this quality. It is the quality of the merged read: in the overlap, the one worked out from both reads. 20 leaves out reads with a base that is wrong more than 1 time in 100. |
| `--max-quality` | 42 | Highest quality written for a base of the overlap, also where both reads show it with a higher one. The bases that one read alone holds keep their quality. Set it to the highest quality of your instrument if that is above 42. |
| `--plain-names` | off | Leave the names of the merged reads as they are. Without it the name of each merged read ends in [what merging found](merge-pairs.md#what-the-name-of-a-merged-read-says): its expected errors to four decimal places, the bases its two reads shared and those on which they differed (`read7;ee=0.1234;overlap=145;differences=3;`). `preprocess demultiplex` reads them from the name. |

At the end two [charts](#charts) are shown: what became of the pairs, and
the lengths of the merged reads, with the mean overlap and the mean
expected errors beside every class of lengths. Pairs that could not be
merged are counted by reason and not written.

**Output** `plate.fastq.gz.pairs.tsv`, `plate.fastq.gz.lengths.tsv` and
`plate.fastq.gz.qualities.tsv`: what became of the pairs, the pairs by
length of the merged read, and the qualities of the merged reads base by
base, described under [reading the
report](merge-pairs.md#reading-the-report).

---

## preprocess demultiplex

Sorts the reads of a plate into donors by the index sequences at the two
ends of every read. The reads are one read per fragment, as FASTQ or
FASTA: the file of a single-end run, or the merged reads of a paired-end
run.

```
immunediscover preprocess demultiplex plate.fastq.gz indices.tsv demux.tsv
```

A read is given to the donor of the row of the sheet whose forward index
stands at its start and whose reverse index stands at its end. A read that
carries no such pair as it lies is looked at from its other end too: which
strand of a fragment is read is chance where a library holds fragments in
both directions. It is then turned round, with its qualities, so that all
reads of the table lie one way, as every later step needs them. There is
one such row at most: an [index sheet](inputs.md#index-sheet-which-indices-belong-to-which-donor) in which a
read could belong to two rows is refused before anything is read. So is
a sheet in which one row is another turned round (the reverse index of
the one, read from its other end, is the forward index of the other, and
the other way round): a read of the one donor that lies the other way
would be a read of the other, and nothing in it says which. Reads with
an array index before the forward index (`--forward-array-index`) are
the exception: turned round they do not start with an array index, and
such a sheet serves them. The command says how many reads it gave to a
donor and what became of the others:

```
Of 1,101,377 reads, 1,041,902 (94.6 %) were given to a donor
  - 520,430 of these (49.9 %) carry their indices when read from their other end; they were turned round, so that all reads of the table lie one way
  - 21,440 (1.9 %) carry a pair of indices but are shorter than 200 bases (--min-length) and are left out
  - 38,035 (3.5 %) carry no pair of indices of the sheet; they are written to demux.tsv.unassigned.fastq.gz
```

The second line is there only when reads were turned round. With `--max-expected-errors` a further line counts the reads left out for
their qualities, and with `--donor-pattern` one counts the reads of the
donors that were not asked for.

Two warnings point to a cause when something is wrong with the whole run:

- **More than nine in ten of the reads were turned round.** Either the two
  files were given to `preprocess merge-pairs` in the wrong order, which
  does no harm, or the sheet describes the reads from their other end. In
  the second case the reads are now the wrong way round for every later
  step, which finds no allele: turn the sheet round instead, as the
  warning says.
- **More than half of the reads carry no pair of indices**, in either
  direction: check the index sequences in the sheet.

At the end the reads per donor are shown as a [chart](#charts); donors
with very few reads are marked.

**Several files of reads of one plate.** When a library gave too few
reads and was made again, a plate has two or more files of reads. Give
the further files with `--more-reads`, after the three names:

```
immunediscover preprocess demultiplex library1.fastq.gz indices.tsv demux.tsv --more-reads library2.fastq.gz
```

All files are read with the one index sheet, the first file first, and
their reads go into the one table: a donor has the reads of all its
libraries. The reads of the table are told apart by their names, so
every read given to a donor needs a name that no other such read has:
reads of two libraries that were numbered alike (`read1`, `read2`, ...
in both) are refused, with both reads named, before a table is left
behind. Give the reads of each library names of their own, for example
with the name of the library before the name of the read. Reads that are
not given to a donor (without a pair of indices, too short, of a donor
left out) may share a name. The counts, the table of wells and the file
of reads without indices cover all files, and a line per file says how
many of its reads were given to a donor, so that a library that failed
can be seen. The files must all be FASTQ or all be FASTA. With
`--forward-array-index` alone, the array index is found out for every
file, because two libraries of a plate can carry different ones. Every
file is given once: the same file twice would count each of its reads
twice, and is refused.

| Option | Default | What it is for |
|---|---|---|
| `--more-reads` | none | Further files of reads of the same plate, read after the first with the same index sheet. The reads of all files go into the one table. |
| `-l`, `--min-length` | 200 | Reads shorter than this are dropped. Set it a little below your amplicon length. |
| `-s`, `--split` | off | Also write one file of reads per donor (FASTQ, or FASTA when the reads have no qualities), into a folder named after OUTPUT with `.split` added: `demux.tsv.split/D1.fastq`. Every result has a folder of its own, so two results of one plate never write into one folder. Files of reads that the earlier run of the same result wrote there and this run does not write again are removed when this run has ended well ([when the results are put in place](#when-the-results-are-put-in-place)); no other file of the folder is touched. A run that stops removes the folder again if it made it and nothing else is in it. The name of every donor must be usable as the name of a file. |
| `--no-unassigned` | off | Do not write the reads without a pair of indices to a file; they are still counted. A file of them that the earlier run of the same result wrote is removed when this run has ended well ([when the results are put in place](#when-the-results-are-put-in-place)). |
| `--max-expected-errors` | none | Leave out reads with more [expected errors](merge-pairs.md#expected-errors-of-a-read) than this (column `expected_errors`). With 1, the reads that are kept most likely hold no error. Without the option no read is left out for its qualities. Needs FASTQ reads, or FASTA reads with `ee=` in their names. Both carry the number to four decimal places, so the merged reads of one run keep the same reads as FASTQ and as FASTA. |
| `--forward-array-index [SEQUENCE]` | off | For libraries with an array index: a further index that every read carries before the forward index of its well. Such a read starts with 2 bases, then the array index, then 24 bases, then the forward index of the sheet. Without the option no array index is expected. With `auto`, or the option alone, a sample of the reads is looked at to find out whether they have an array index and which is the most common one; that one is used, or none if the reads start with the forward index. With a DNA sequence, only reads with that array index are assigned; it is written like an index of the sheet (bases, and the letters for several bases) and is not a pattern. |
| `--donor-pattern` | none | Keep only the donors in whose name this pattern (regular expression) is found. It is looked for anywhere in the name: `D1` keeps D1, D10 and AD1. Write `^` for the start and `$` for the end of the name: `^D1$` keeps D1 alone, `^P2-` every donor whose name starts with P2-. The reads of the other donors are counted (`donor left out`) and written nowhere. A pattern that is found in no donor of the sheet is refused. |

**Output** `demux.tsv.gz`: one row per read given to a donor. The table
is written while the reads are split. Of every read in it the command
keeps a sum of its name, to make sure that no name is given to two
reads, and of every well its counts and sums. So the memory it needs
grows with the plate, by about 30 bytes per read given to a donor:
measured, 2,000 reads took 33 MB, one million 61 MB and two million 87
MB, so ten million should take about 300 MB.

The files of a run are named after OUTPUT without `.gz`: `demux.tsv` and
`demux.tsv.gz` give the same table, `demux.tsv.gz`, the same files
beside it (`demux.tsv.wells.tsv`, `demux.tsv.reads.tsv`, ...) and the same
record of the run, `demux.tsv.run.tsv`. A run replaces what an earlier
run of the same name wrote, also files it does not write again.

| Column | Meaning |
|---|---|
| `well`, `donor` | Where the read belongs. |
| `name` | Name of the read. |
| `genomic_sequence` | The sequence of the read, whole: with its indices and, for a library with an array index, with what stands before them. |
| `expected_errors` | The [expected number of errors](merge-pairs.md#expected-errors-of-a-read) of the read, from its qualities (FASTQ) or from `ee=` in its name (FASTA). Empty when neither is there. `search exact` and `discover alleles` carry it into their tables, as the mean and median over the reads of every row; nothing is decided by it. |

**Output** `demux.tsv.gz.gzi`: an index of the table, for programs that
show or read a part of it without unpacking all of it (the [web
app](web-app.md#files-and-downloads) does). The table is gzip written in
blocks, the format of `bgzip`: everything that reads a gzipped table
reads it, and the index can be deleted without harm. The commands of
this program do not need it.

**Output** `demux.tsv.wells.tsv`: one row per well of the index sheet
that can take reads (without the donors that `--donor-pattern` leaves
out). Check it for empty or weak wells, and for which pair of indices a
well was told by. A well that got no read has the count 0 and nothing in
the columns after it; the command warns of such wells, because no later
table has a row of them.

| Column | Meaning |
|---|---|
| `well` | The row of the index sheet, from 1. |
| `donor` | The donor of that row. |
| `forward_index`, `reverse_index` | The two indices of that row, as the sheet has them: the reads of the well start with the one and end with the other. |
| `count` | Reads given to the well. |
| `mean_length`, `std_length` | Mean and standard deviation of their lengths (that of a sample, divided by one less than the reads). `std_length` is empty for a well with a single read. |
| `expected_errors_median` | The median of the [expected errors](merge-pairs.md#expected-errors-of-a-read) of its reads. Empty when the reads have neither qualities nor the number in their names. |
| `overlap_mean` | For reads merged by `preprocess merge-pairs`: the mean number of bases that the two reads of a pair shared, [from the names of the reads](merge-pairs.md#what-the-name-of-a-merged-read-says). Empty when the names do not say. |
| `overlap_differences_mean` | The mean number of bases of the overlap on which the two reads differed. A well with clearly more than the others was read worse, or holds fragments of another length. |
| `reads_with_overlap_differences` | Reads whose two reads differed at one base or more. |

**Output** `demux.tsv.reads.tsv`: what became of the reads. One row per
outcome that occurred: `outcome` (`given to a donor`, `donor left out`,
`too short`, `too many expected errors`, `no pair of indices`), its
`reads` and their `share` of all reads. `given to a donor` is the number
of rows of the table of reads; `donor left out` are the reads of donors
that `--donor-pattern` did not keep. When fewer than half of the reads
carry the pair of indices of a donor and pass the limits, the run warns
of it.

**Output** `demux.tsv.array-indices.tsv`, written when the array index
was found out from the reads (`--forward-array-index auto`): every array
index seen in the sample (`array_index`; `none` for reads that start
with the forward index of a well), its `reads`, its `share` of the reads
that fit the sheet, and which one was `used`. With `--more-reads` the
table has these rows for every file of reads, with the name of the file
in a first column `file`.

**Output** `demux.tsv.unassigned.fastq.gz`: the reads that carry no pair
of indices of the sheet, as they were read (`.unassigned.fasta.gz` when
the reads have no qualities). Written only when there are such reads; a
file that the earlier run of the same result wrote is removed when this
run has ended well, also when this run writes none (`--no-unassigned`;
[when the results are put in place](#when-the-results-are-put-in-place)).
Look into it
when the share is high: the first bases of these reads show what stands
where an index was expected.

---

## search exact

Finds the database alleles that occur **exactly** in the reads and reports,
per donor, how many reads support each, together with the bases next to
the allele (the recombination signal). Use it to genotype donors with a
database you trust.

```
immunediscover search exact demux.tsv.gz IGHV.fasta exact.tsv -g V
```

**Which allele a read counts for.** An allele that is a part of a longer
allele of the database lies wherever the longer one does. A read counts
for the longest allele at a place and not for the alleles inside it, so
a donor that carries the longer allele is not given the shorter ones as
well, and no read is counted twice for a gene. There is one exception,
where the heptamer says which of the two it is. IGHD1-1 begins with
`GGTACAAC` behind the heptamer `CACGGTG`. An allele of it that has lost
one of the two `G` gives reads with `CACGGTG` and `GTACAAC`, and the last
`G` of the heptamer makes up for the lost one: the longer allele can be
read there as well, but what stands before it is then no heptamer
(`CCACGGT`). The shorter allele is counted when, at every end where the
two differ and a gene of this type has a signal, the three bases of the
heptamer that recombination needs stand right beside the shorter one and
not beside the longer one, and more of the seven agree with the usual
heptamer there. The same holds for two
entries that overlap at a place of the read, neither inside the other:
they are parts of one sequence that were cut at different ends, and a
read that holds both cannot tell which of them it is. It is counted
once, for the longer of the two, or for the one that begins first when
they are equally long; the command warns and names the entries, which
are worth a look in the database. Two names of the database
with the same sequence are one allele: its reads are reported under the
name that stands first, and the command says which names that concerns.

**An allele the donor does not have.** A donor can have an allele that is one
of the database with a base or more added at the end of the gene. The one of
the database lies in all of its reads and is counted, though the donor does
not have it: there is nothing longer in the database to count them for. An
allele that has lost a base there can do the same, as above, when the
database does not have it. The heptamer shows both: it stands some bases
farther out than beside the gene in other donors, or farther in. The command
then warns, with the alleles, the number of donors and the number of bases.
It takes nothing away, because the entry of the database may as well be cut
at another base. `discover alleles` reports the sequence that the donor has;
add it to the database, also when a single donor has it (`table to-fasta`
without `--min-donors 2`), and search again. Of the 361 signals beside the
genes of the seven human loci in the reference genome (GRCh38) none gives
this warning.

**A D gene of a few bases.** So few bases stand elsewhere in a locus by
chance. The gene TRDD1 is `GAAATAGT`, and 28 bases before it the human genome
has `GATATAGT`. On a made-up plate on which a few donors had an allele with
just these bases, every donor whose reads reach so far seemed to have it.
An allele of fewer than 12 bases is therefore counted only where the
three needed bases of a heptamer stand next to it on one side at least; the
command says which alleles were found elsewhere, and in how many reads. This
holds for D genes, which have a signal on both sides.

An allele that holds an `N` (a base that is not known) cannot lie
unchanged in a read and is not looked for; the command names those too.
An allele is looked for as it stands in the database, not as its
reverse complement: the reads have to be written in the direction of the
database. A line of the reads table that repeats an earlier line (the
same name, well, donor and sequence) is the same read written again and
is counted once; the command says how many there were. Two different
reads under one name are refused, as in every command that reads the
table ([Demultiplexed reads](inputs.md#demultiplexed-reads)).

**A read that cannot be compared.** A read is made of the bases A, C, G
and T, and `N` where a base was not read. A read that holds another
letter (a gap sign, a letter of another alphabet) cannot be compared
with an allele: it is left out, and the command says how many such reads
there were and shows the first, with the letter and its place. `search
heptamer` does the same. An `N` in a read agrees with no base: an
allele that holds one is not found there, and an `N` beside an allele
makes no version of the neighbouring bases of its own
([Counts](columns.md#counts)).

**When nothing is reported.** If no allele of the database lies
unchanged in any read, or the read border leaves none of the places to
count, the command stops with an error that says which of the two it
was and what to check. If alleles were found but none in reads enough
for the thresholds, that is a result: the table is written with its
header and no rows, and a warning names the thresholds and the most
reads an allele had in a donor.

### Options

| Option | Default | What it is for |
|---|---|---|
| `-g`, `--gene` | V | Gene type: `V`, `D` or `J`. Decides on which side of the allele the recombination signal is expected. |
| `-c`, `--min-count` | 5 | Minimum reads of an allele in a donor (`count`: all reads that contain the allele, whatever is next to it). |
| `-r`, `--min-ratio` | 0.1 | Minimum reads relative to the best allele of the same gene in the donor (`ratio`). Removes weak second alleles that are errors. This is as high as it should be: on made-up plates on which alleles are copied very unequally, 0.02 to 0.1 gave 29 to 31 wrong genotypes of about 4,500, and 0.2 gave 137, all of them donors whose second allele was removed. On ordinary plates none of these values changed a genotype. |
| `--min-full-count` | as `--min-count` | Minimum reads that show the allele with the same bases next to it (`full_count`; a read with one of these bases read differently [counts with the others](columns.md#counts)). It cannot be larger than `--min-count`, of which these reads are a part. An allele that passes `--min-count` and `--min-ratio` but has no version of the neighbouring bases with this many reads is not reported; a warning names such alleles and says in how many donors it happened. |
| `--min-full-ratio` | as `--min-ratio` | Minimum of those reads relative to the best of the same gene in the donor (`full_ratio`). |
| `--min-donor-median-ratio` | 0.05 | Minimum for the reads of a donor relative to what a donor of the plate usually has (`donor_to_cross_donor_median_ratio`). A well below it is all but empty: what stands in it may have come from other wells, and of two alleles one can be missing by chance. Nothing of it is reported, and a warning names the well. 0 reports every well. |
| `--min-allele-median-ratio` | 0.05 | Minimum for the allele's share of the donor's reads relative to the share it usually has across donors. Removes alleles present in a trace amount compared with other donors (cross-contamination). Shares are compared, not reads: a donor with few reads has few of every allele. |
| `--min-gene-median-ratio` | 0.05 | The same for the whole gene. |
| `--rss` | heptamer | Which parts of the recombination signal to report next to the allele: any of `heptamer`, `spacer`, `nonamer`, comma-separated. The spacer and the nonamer are cut by the length of the spacer of the gene ([The recombination signal](#the-recombination-signal)). For D genes every part is reported, on both sides. |
| `--spacer-bases` | what the reads show | Length of the spacer of the recombination signal, 12 or 23, for every gene; for D genes two lengths may be given, before and after the gene, as in `12,23`. Without it the length is worked out gene by gene from the reads ([The recombination signal](#the-recombination-signal)). Only where the spacer or the nonamer is reported; otherwise the option is refused. |
| `--rss-side-bases` | none | Report a fixed number of bases on the signal side instead of the signal parts. |
| `--far-side-bases` | 13 | Bases to report on the other side of the allele. |
| `--flank-variants` | 1 | How many versions of the neighbouring bases to report per allele. |
| `--read-border` | 0 | Bases at each end of the read that the bases reported on the side of the recombination signal must stay clear of: the parts named with `--rss`, or the bases of `--rss-side-bases`. A read in which they reach into them, or which ends before them, is not counted for the allele. |
| `--adjust-rss-side` | off | Shorten `--rss-side-bases` per gene automatically so that the bases stay clear of `--read-border`. Needs both of these options; without them the command stops and says so. |
| `--adjust-share` | 1 | With the option above: share of a gene's reads that must be clear of the border. |
| `--reference-genes` | none | Reference genes; adds columns with counts relative to them ([below](#counts-relative-to-a-reference)). A gene can be named once, as the gene or as one of its alleles: the columns are named after the gene. A name under which no read can be counted is refused before the reads are read, with what the database holds instead: a gene or allele the database does not have, an allele that holds an `N`, or one whose reads are counted under another name of the same sequence. |
| `--allele-thresholds` | none | Table of allele names with a minimum `allele_share_of_gene` for each ([format](inputs.md#per-allele-and-per-gene-limits-optional)); the name of a gene stands for all its alleles. The alleles listed are held to it instead of `--min-ratio` and `--min-full-ratio`, so an allele that is expected at a low share can be given a lower limit than the others. The command names the alleles this applies to. The table is checked before the reads are read: a name the database does not have, a name twice and a limit that is no share from 0 to 1 are refused with the line. |
| `--gene-thresholds` | none | Table of gene names with a minimum `gene_share_of_donor` for each; the name of an allele stands for that allele alone. Checked as the table above. |
| `--gene-prefix` | every gene | The genes whose reads are a donor's reads: those whose name starts with this text, for example `IG`. The others are control genes. They are reported like the rest, but their reads are not counted among the reads of a donor (`donor_count`), and the three median ratios are not applied to them. Without the option every gene of the database counts. A text that no allele name starts with is refused. |
| `--compare-fasta` | none | A second FASTA; adds the column `in_compared_fasta`, saying whether each sequence is in it. |
| `--write-unfiltered` | off | Also write every match before the thresholds, to `<output>.unfiltered.tsv.gz`, for troubleshooting. |
| `--spill-output` | none | Also write what the marks of [possible spill-over](#possible-spill-over) rest on, to this file. |
| `--max-reads` | 0 | Use only the first N reads (0 = all). For quick tests. |

### Output

One row per allele found in a donor (and, with `--flank-variants` above
1, per version of the neighbouring bases). The rows are ordered by
donor, allele and well, whatever the order of the reads and whatever
`--reference-genes` names.

The columns of [the plate](columns.md#the-plate) are those of the rows
in the table. A filter on them takes rows out, which changes the totals
and medians of the rows that stay; so the columns are computed and the
five filters applied again until every row that is left passes them. The
command says how many rows each filter took.

The table is built like every table of sequences; the shared columns are
defined once, in [Columns of the result tables](columns.md):

| Columns | What they are |
|---|---|
| `well`, `donor`, `gene`, `allele_name`, `sequence` | [Identity](columns.md#identity). Every row is an allele of the database, so `allele_name` is its name there. |
| `count`, `ratio`, `full_count`, `full_ratio`, `flank_index` | [Counts](columns.md#counts). |
| the neighbouring bases | This command's own columns, see below. |
| `gene_count`, `donor_count`, `allele_share_of_gene`, … | [The plate](columns.md#the-plate). The filters `--min-donor-median-ratio`, `--min-allele-median-ratio`, `--min-gene-median-ratio`, `--allele-thresholds` and `--gene-thresholds` act on these. |
| `copies`, `donors_seen`, `carriers`, `segregates` | [Evidence](columns.md#evidence), as far as it can be said without sequences outside the database. |
| `expected_errors_mean`, `expected_errors_median` | [Read quality](columns.md#read-quality). |

Neighbouring bases, depending on `-g` and `--rss`; the parts of the
signal named with `--rss` stand in this order, whatever order they were
named in:

| Gene type | Columns |
|---|---|
| V | `prefix` (`--far-side-bases` before the allele), then `heptamer`, `spacer`, `nonamer` after it |
| J | `heptamer`, `spacer`, `nonamer` before the allele (the heptamer next to it, the nonamer furthest away), then `suffix` (`--far-side-bases` after it) |
| D | `pre_nonamer`, `pre_spacer`, `pre_heptamer` before; `post_heptamer`, `post_spacer`, `post_nonamer` after |
| any, with `--rss-side-bases` | `prefix`, `suffix`, `prefix_len`, `suffix_len` |

A part that the read does not reach is shorter, or empty, and `spacer`
and `nonamer` are empty where the length of the spacer is not known.
The table has the same columns whatever is found.

Optional columns: `in_compared_fasta` (with `--compare-fasta`: `true` if
the sequence is in that file); `count_<gene>_ratio` and
`gene_count_<gene>_ratio` (with `--reference-genes`,
[below](#counts-relative-to-a-reference)).

### The recombination signal

Next to a gene lies its recombination signal: a heptamer next to the
gene, a spacer, and a nonamer. A V gene has it after its end, a J gene
before its start, a D gene on both sides. The spacer has 12 or 23 bases,
and which of the two differs between loci, because a signal with 12
recombines with one of 23: 23 after a V gene of the heavy chain and of
the lambda locus, 12 after one of the kappa locus; 23 before a J gene of
the heavy chain and of the kappa locus, 12 before one of the lambda
locus and of the T cell receptor loci; 12 on both sides of a D gene of
the heavy chain, 12 before and 23 after one of the T cell receptor beta
locus. So the place of the nonamer, and the end of the spacer, depend on
the gene.

The program does not tell the length from the name of the gene:
databases name genes in many ways, and a name is no evidence. The reads
show it. For every gene, and every side of it with a signal, the nine
bases behind a spacer of 12 and those behind a spacer of 23 are compared
with the usual nonamer (`ACAAAAACC` after a gene, `GGTTTTTGT` before
it), over all reads that show an allele of the gene, in every donor. A
nonamer may differ from the usual one in a few bases, but nine bases
taken by chance agree with it in about two. The length of the spacer is
the one behind which the reads agree in at least five of the nine bases
on average, and in at least two more than behind the other length. A
base that was not read agrees with none.

Where the reads do not say (nothing like a nonamer at either place, one
at both, or reads that end before either), the length is not known: the
columns `spacer` and `nonamer` of that gene are left empty, `--read-border`
keeps clear what is reported of its signal (the heptamer), and a warning
names the gene. `--spacer-bases` gives the length for every gene instead.
The heptamer lies next to the gene whatever follows and is always cut.

The reads are asked only where `spacer` or `nonamer` is reported and
`--spacer-bases` is not given. The command then says how many genes
have which length, and writes the evidence to `<output>.spacer.tsv`
(beside the result, without `.gz`), one row for every gene and side:

| Column | Meaning |
|---|---|
| `gene`, `side` | The gene, and the side of it the signal is on: `before` or `after`. |
| `reads` | The reads that show an allele of the gene. |
| `reads_12`, `agreement_12` | Of them, the reads that hold all nine bases behind a spacer of 12, and how many of these bases agree with the usual nonamer, on average over those reads. Empty where no read reaches them. |
| `reads_23`, `agreement_23` | The same behind a spacer of 23. |
| `spacer_bases` | The length the reads show: 12, 23, or empty where they do not say. |

### Counts relative to a reference

With `--reference-genes`, every row gets two columns for each reference,
named after its gene. Both compare numbers of the same well, the one of
the row:

| Column | Meaning |
|---|---|
| `count_<gene>_ratio` | `count` of the row divided by the reads of the reference in the well: the `count` of the reference allele, when an allele was named, or the reads of all alleles of the reference gene, when a gene was named. |
| `gene_count_<gene>_ratio` | `gene_count` of the row divided by the `gene_count` of the reference gene in the well: the reads of the gene of the row beside those of the reference gene. 1 in the rows of the reference gene itself. |

In a well without reads of the reference both are empty, and the command
says in how many donors that happened. The columns are added to the rows
as they stand: a reference changes neither the rows nor their order.

### Possible spill-over

Reads sometimes end up in a well they do not belong to: a droplet is
carried over when the plate is filled, or an index is read wrongly. Such
reads bring the alleles of the other well with them, in small numbers.
Most of them stay below the thresholds and never reach the table. Some
pass, and the donor then seems to be heterozygous for genes of which it
carries one allele, or to have a third allele.

The command looks for this on every plate and marks the wells in which
it may have happened. It takes nothing out of the table: the mark is a
reason to look at the well. On most plates every donor sits in one well,
so a well is spoken of below by its donor, and the columns are named
after the donor; what holds for [a donor in two
wells](#a-donor-in-two-wells) is said further down.

**Alleles with few reads.** An allele has few reads in a donor when it
has at least three reads and less than half the reads of the allele of
the same gene with the most reads in that donor. With more it is a main
allele of the donor. Every allele found in the reads is counted, also
those that the thresholds keep out of the table, because that is where
most reads of another well are. Every donor has some: an allele can be
read poorly, and a read now and then lands in a well it does not belong
to. So their number alone says little, and it is asked which alleles
they are.

**Every well is held against every other.** Reads of another well bring
its main alleles, and those of them that are no main alleles of the donor
looked at can show here, in few reads. What the well shows of these
alleles, which of them it has in few reads and which not at all, is then
explained in two ways:

- *Some of its reads came from that well.* An allele then has few reads
  here if enough of its reads came along: the more reads it has there,
  the likelier. How large a share of the reads came from there is not
  known, so eight shares from 1 to 50 percent are tried and averaged.
- *None did.* An allele then has few reads here as often as it has them
  in the other wells of the plate that do not carry it, or because some
  reads of the whole plate came here, of every allele as many as the
  plate has of it. This is what happens when indices hop: 0.2 to 6
  percent of the reads were found under a wrong index on sequencers with
  patterned flow cells ([Costello and others,
  2018](https://doi.org/10.1186/s12864-018-4703-0)). Shares from nothing
  to 8 percent are tried, small ones held to be the likelier, on both
  sides of the comparison.

The column `donor_spill_log10_ratio` says how many times likelier the
first makes what is found than the second (a likelihood ratio), for the
well for which this is the most. So an allele counts by what it can tell:

- An allele that has few reads all over the plate is read poorly, or is
  an error of a common allele, and counts for little.
- An allele that few donors have, and that is here in few reads, points
  to those donors.
- An allele of the other donor that is missing here counts against its
  well. The reads of a well bring all its alleles, so for the well they
  come from nearly all of them are here, and for a well that merely
  shares some common alleles many are missing.

**The mark.** A donor is marked when the ratio is at least 10,000, a 4 in
the column, and the likeliest well is named as the one the reads may
come from. A plate of 100 wells has about 10,000 pairs of wells to be
held against each other. Where no reads changed wells, a pair reaches a
ratio of 10,000 at most once in 10,000 times, so that no more than one
donor is expected to be marked by chance on such a plate; in truth it
is [far fewer](#how-far-to-trust-a-mark). On a plate of more wells the
ratio has to reach the number of pairs: 147,072 for 384 wells, a 5.2 in
the column. On a smaller plate it stays at 10,000.

A second well is named when it reaches the same limit with what the
first leaves unexplained. What a named well explains is then no longer
taken for something that happens on this plate by itself, and all wells
are weighed again, until no more is explained: where one well spilled
into many, its alleles have few reads in many wells, and would else be
taken for alleles that are read poorly. Should two wells be equally
likely, the one whose donor comes first in the alphabet is named: the
order of the reads decides nothing.

#### A donor in two wells

Reads pass from one well to another, not from one donor to another. A
donor that the index sheet names for two wells is therefore looked at
well by well, and each of its wells is one of "the donors" above, with
its own reads, its own alleles with few reads and its own mark.

- One well of the donor can be marked and the other not. The columns
  below say what holds for the well of the row (`well`), and a clean
  well is not marked because the donor's other well received reads.
- The two wells of a donor hold the same alleles, so reads of the one in
  the other cannot be seen this way, and are not looked for. An allele
  that the donor carries as a main allele in its other well is its own
  in this well too, however few reads it has here: it does not count as
  an allele with few reads. A well of the same donor is never named as
  the well the reads may come from.
- A well is named by its donor. Where the donor sits in two wells the
  well is written with it, as in `D07 (well 31)`, so that it is clear
  which of the two is meant.

The command says what it marked, and the table has these columns:

| Column | Meaning |
|---|---|
| `allele_few_reads` | `true` when the allele of the row is one of the donor's alleles with few reads. |
| `donor_alleles_few_reads` | How many alleles with few reads the donor has, those that are not in the table included. The same in every row of the donor. |
| `donor_spill_log10_ratio` | How many times likelier what the donor's well shows is with reads of the likeliest other well than without, as a power of ten: 6 stands for a million times, 0 for as likely, and below 0 no other well explains it better than none. The same in every row of the donor, also of one that is not marked. Empty when no other well carries an allele that could show here. |
| `donor_possible_spill` | `true` in every row of a donor that is marked. |
| `donor_spill_from` | The donors whose wells the reads may come from, the likeliest first, separated by `;`. A donor that sits in two wells is written with the well, `D07 (well 31)`. Empty for a donor that is not marked. |
| `donor_spill_alleles` | For each of them, in the same order, how many of the alleles with few reads are its main alleles, those not counted that a donor named before it carries. |
| `spill_from` | In the row of an allele with few reads of a marked donor: the first of the donors named that carries it as a main allele. Empty when none does. |
| `spill_from_count` | The reads of the allele in that donor. |

**What a mark rests on.** With `--spill-output` the command also
writes, for every allele with few reads of every donor, the donors that
carry it as a main allele. This is the table to read when you want to
see why a well was named, or whether another explains the alleles as
well. An allele has one row for each such donor, the likeliest well
first, and a single row with the columns of the other well empty when no
other donor carries it.

| Column | Meaning |
|---|---|
| `well`, `donor`, `gene`, `allele_name` | The well and its donor, and the allele with few reads there. `well` is empty when the table of the command has no wells. |
| `count` | The reads of the allele in the well. |
| `ratio` | Those reads beside the reads of the main allele of the gene in the well. |
| `reads_share` | Those reads as a share of all reads of the well that show an allele. |
| `reported` | `true` when the allele is in the table of the command as an allele of the donor, in any of its wells; `false` when the thresholds keep it out. |
| `few_reads_elsewhere` | How often the other wells that do not carry the allele have few reads of it: 0.5 for one in two. The wells of which a well named for them explains the allele are left out, and half a well with and half a well without are added, so that it is never 0. The lower it is, the more an allele with few reads tells. |
| `other_well`, `other_donor` | A well of another donor that carries the allele as a main allele, and that donor. |
| `other_count`, `other_reads_share` | The reads of the allele in that well, and their share of its reads. |
| `share_times` | `other_reads_share` beside `reads_share`: how many times larger the share is there. |
| `is_spill_from` | `true` when that well is the one named for the allele in `spill_from`. |
| `other_foreign_alleles` | How many alleles the reads of that well would bring: its main alleles that are not main alleles of the well of the row, and that could show there. An allele could not where its gene has so few reads that three are half of those of the main allele. The same in every row of the two wells. |
| `other_foreign_alleles_found` | How many of them the well of the row has with few reads. |
| `other_log10_ratio` | How many times likelier what the well of the row shows is with reads of that well than without, as a power of ten. The highest of a well is its `donor_spill_log10_ratio`. The same in every row of the two wells. |

For a well, compare `other_log10_ratio` between the other wells: a well
that is less than 1 below the one that is named, not ten times less
likely, may as well be the one the reads come from. The two columns
before it say how much of what each would bring is there. An allele with
few rows is carried by few donors and points to them; one with many rows
could come from anywhere. The wells of the donor itself are never among
the other wells.

#### How far to trust a mark

A mark is seldom wrong, and a well without a mark is not shown to be
clean. Both were measured on made-up plates of 94 donors, in which it is
known which wells received reads and from where; 30 plates of every kind.
The alleles of a donor are drawn for every gene by itself there.

| Added to a well | Wells that received it | Marked | The right well named first |
|---|---|---|---|
| 2 % of the reads of another, in 3 wells of the plate | 90 | 10 | 9 |
| 5 % | 90 | 42 | 42 |
| 10 % | 90 | 65 | 62 |
| 20 % | 90 | 79 | 76 |
| 40 % | 90 | 70 | 65 |
| 10 %, in 15 wells of the plate | 450 | 325 | 317 |
| 10 %, in 30 wells | 900 | 617 | 602 |
| 10 %, in 45 wells | 1,350 | 842 | 824 |
| 10 %, in 3 wells with a fifth of their own reads | 90 | 59 | 39 |
| 40 %, in 3 wells with a fifth of their own reads | 90 | 60 | 18 |

Of the 47,000 wells on these plates that had received nothing from any
one well, none was marked, also not where 0.5 or 2 percent of all reads
had hopped over the plate. What is not seen, or not rightly:

- The two donors carry the same alleles. The reads of the other well
  then add to the donor's own.
- The reads that came along are few: with 2 percent, too few alleles
  reach three reads.
- The reads of the other well are more than about a third of the reads
  of the well, which a well that amplified poorly reaches soon. The
  alleles of the other well then no longer have few reads beside the
  donor's own, and those that have may be the donor's. The well is often
  marked, but the well that is named is often another one.
- The reads come from several wells, a few from each. Two wells that
  each gave a tenth of their reads are both named as a rule.
- One well spilled into most of the others. Its alleles then have few
  reads almost everywhere: of 60 wells of a plate that had received a
  tenth of the reads of one well, two in ten were marked.

A mark can be wrong where many genes are inherited as one piece. Donors
then share whole sets of alleles, and the alleles that are read poorly
in one donor can all be main alleles of another by descent. On plates
with nothing spilled over, in which one allele in six is read poorly, no
well of 3,760 was marked with genes inherited one by one or up to ten
together, and 11 of 3,008 with twenty or forty together from only eight
ancestors. Before leaving out a marked donor, look at its alleles with
few reads: those that have few reads in most donors who carry them speak
against the mark.

When the wells of a row share one index and those of a column the other,
a read whose one index is wrong lands in a well of the same row or
column, not anywhere on the plate. A well with far more reads than the
others can then be marked for reads that hopped, and the well named is
mostly the one that gave the most of them.

The alleles of a marked donor that pass the thresholds are in the
table as its alleles. Whether to keep the donor, to raise `--min-ratio`,
or to repeat the well is for you to decide.

---

## search heptamer

For V genes: finds where each allele ends by looking for the heptamer
that follows it, and reports, per donor, the alleles as they end in the
reads. An allele whose real end differs from the database shows as a
sequence with a `db_distance` above 0.

```
immunediscover search heptamer demux.tsv.gz IGHV.fasta hept.tsv summary.tsv
```

Each allele of the database is looked for without its last bases
(`--ignore-end`), so that an allele is found whose end is not the one
the database has. Where a read holds such a shortened allele, the end is
taken from the read, by the first of these rules that applies:

1. A heptamer stands where the database has the end of the allele: one
   of the list, or seven bases within `--max-heptamer-distance` of one.
   The sequence ends there. This is the usual case. The bases before the
   heptamer are those of the read, so an allele whose last bases differ
   from the database shows as a sequence of its own. Where several
   alleles lie at the place and more than one of their ends is followed
   by a heptamer, the end whose seven bases are nearest to a listed
   heptamer counts, and of equally near ones that of the longest allele.
   Two heptamers cannot share bases: where seven bases that are nearer
   to a listed one overlap those at the end of the database, they are
   the heptamer. An allele that is longer by `CA` and is followed by
   `CACAGTG` has `CACACAG` at the end of the database, one base from a
   listed heptamer, and is still seen at its full length.
2. A heptamer of the list stands further on, or earlier: the sequence
   runs up to the first one after the shortened allele that is no more
   than 19 bases behind the end the database gives. This is how an
   allele is seen that is longer or shorter than the database has it.
3. No heptamer is recognised, but the read holds an allele of the
   database unchanged: the read counts for that allele. An allele is
   never reported cut short because its heptamer was not recognised.
4. Seven bases within `--max-heptamer-distance` of a listed heptamer
   stand elsewhere, no further out than in rule 2: the sequence runs up
   to those nearest to a listed heptamer, and of equally near ones to the
   first.
5. Otherwise the read does not say where the allele ends, and it is not
   counted for the allele. The command says how many such reads there
   were; if they are many, the heptamer of these alleles may be missing
   from the list.

Why no further than 19 bases: where the database is right, the
recombination signal begins at the end it gives, and the heptamer (7
bases) and the shorter spacer (12 bases) fill the next 19. A heptamer
further out is not that of the allele. It can stand there by chance: in
a hundred random bases, as many as a read may show behind a V gene, one
of the listed heptamers stands in one case of 23 to 35, depending on the
chain. An allele whose own heptamer is not on the list would then be
reported with all bases up to that one, as a new sequence. The alleles
of one gene end at most two bases apart (V alleles of KIARVA), so that
19 bases also cover an entry of the database that lacks its last bases.
An entry that lacks more is reported as the database has it, with an
empty `heptamer`: complete such entries first.

What a sequence is called follows from its bases alone. A sequence that
is in the database has the name of that allele and a `db_distance` of 0,
whichever shortened allele led to it: alleles that differ only in their
last bases are found by the same shortened form, and a read of one of
them is that allele. Any other sequence is named after the allele it is
nearest to. A read counts once for a sequence. The seven bases of a
read are compared with a heptamer base by base, and a base that was not
read (`N`) agrees with none. A sequence that holds an `N` is not
reported, and an allele whose shortened form holds one is not looked
for; the command counts the one and names the other. A read that holds a
letter that is neither a base nor `N` cannot be compared and is left
out, as in [`search exact`](#search-exact).

| Option | Default | What it is for |
|---|---|---|
| `--chain` | IGHV | `IGHV`, `IGKV` or `IGLV`: which heptamer list to use. |
| `-j`, `--heptamers` | heptamers.json | File with the accepted heptamers ([format](inputs.md)). |
| `--max-heptamer-distance` | 1 | Bases of the seven of a heptamer in the read that may differ from a listed heptamer: 0 to 6 (with 7 any seven bases would be one). |
| `--ignore-start` | 0 | Bases at the start of each database allele that are not looked at, for reads that do not hold them. Sequences are then compared without these bases: they are not counted in `db_distance`, and `sequence` has them as its nearest allele has them. |
| `--ignore-end` | 8 | Bases to ignore at the end of each database allele; the end is then taken from the read as described above. An allele that has no more bases than the two options leave out is refused. |
| `-c`, `--min-count` | 1 | Minimum reads of a sequence in a donor (`count`). |
| `-r`, `--min-ratio` | 0 | Minimum reads relative to the best sequence of the same gene in the donor (`ratio`), as in `search exact`. |
| `--min-ratio-within-allele` | 0.25 | Minimum reads relative to the best sequence rebuilt from the same database allele in the donor (`ratio_within_allele`). Removes rarely seen ends. |
| `--max-reads` | 0 (all) | Use only the first reads. For quick tests. |

**Output** `summary.tsv`, one row per donor, rebuilt sequence and
heptamer, built like every table of sequences
([Columns of the result tables](columns.md)):

| Columns | What they are |
|---|---|
| `well`, `donor`, `gene`, `allele_name`, `nearest_allele`, `sequence`, `db_distance` | [Identity](columns.md#identity). `sequence` is the allele up to the heptamer; `nearest_allele` the database allele it is, or is nearest to. |
| `count`, `ratio`, `full_count`, `full_ratio`, `flank_index` | [Counts](columns.md#counts). The heptamer takes the place of the neighbouring bases: `full_count` are the reads with this sequence and this heptamer. |
| `heptamer` | The heptamer found after the sequence. Empty where none was recognised and the reads hold the database allele unchanged (rule 3 above). |
| `ratio_within_allele` | `count` relative to the best sequence with the same `nearest_allele` in the donor. |
| `gene_count`, `donor_count`, `allele_share_of_gene`, … | [The plate](columns.md#the-plate). |
| `copies`, `donors_seen`, `carriers`, `segregates` | [Evidence](columns.md#evidence), as in `search exact`. |
| `expected_errors_mean`, `expected_errors_median` | [Read quality](columns.md#read-quality). |

**Output** `hept.tsv.gz`, one row per read and sequence it shows, in the
order of the reads: `well`, `donor`, `nearest_allele`, `sequence` (the
allele as found, up to the heptamer), `full_match` and `trimmed_match`
(positions in the read, first and last base counted from 1, of the
allele as found up to the heptamer and of the shortened allele that
led to it; the bases of `--ignore-start`, which the read need not hold,
are in neither, so `full_match` is then shorter than `sequence`),
`db_length` (the length of
`nearest_allele`), `full_length` (the length of `sequence`), `heptamer`,
and `expected_errors` of the read.

A search that finds no allele in any read, or none above the thresholds,
writes the same tables with their columns and no row, and says so in the
log.

---

## search genome

Finds where candidate alleles lie in a genome. Every candidate is looked
for in both orientations, and its nearest place is written beside it:
chromosome, position and number of differences. With it comes the
nearest place on any other chromosome, which shows how sure the first
is.

```
immunediscover search genome novel.tsv.gz located.tsv grch38
```

- `novel.tsv.gz`: the candidates, for example the result of
  `discover alleles`.
- `located.tsv`: where to write them with their places (`.gz` is added).
- `grch38`: the genome. `grch38`, `t2t` and `grch37` are the human
  genome at the UCSC server, with its latest patches. The genome is not
  downloaded: only the regions that hold immunoglobulin genes are
  fetched, a megabyte or less. A genome file of your own works as well.
  See [Genome](inputs.md#genome). Several genomes can be given; they are
  searched as one.

No other program and no index is needed. The candidates stay on your
computer: only stretches of the public genome file are fetched.

| Option | Default | What it is for |
|---|---|---|
| `--chromosome` | none | Keep only the candidates whose nearest place is on this chromosome: in the human genome 14 for the heavy chain, 2 for kappa, 22 for lambda. Written `14`, `chr14` or `chromosome 14`; any chromosome the genome has can be named, of any species. A chromosome of which nothing was read is refused, and the message lists the chromosomes the genome has. Without the option every candidate is kept. |
| `--region` | the regions with immunoglobulin genes | A stretch of the genome to look in instead, written as for a genome browser: `chr2:88500000-90500000` (record, first and last base counted from 1). May be given several times. Needs one of the named genomes or a `.2bit` file. A stretch that reaches past the end of its record is read up to the end; one that begins after the end is refused. |
| `-n`, `--name-column` | allele_name | Column with the names. |
| `-s`, `--sequence-column` | sequence | Column with the sequence; several, comma-separated, are joined in the order given (`-s left,sequence,right`), as in `table to-fasta` and `table exclude`. |
| `-i`, `--min-identity` | 0.8 | How near a place must be to a candidate to count: the share of the candidate's bases that are known to be equal. 0.8 allows one difference per five bases, enough to find the nearest relative of a gene that the genome does not hold. The share is taken exactly, rounded down to whole bases: a candidate of 100 bases counts where it has 20 differences or fewer, one of 296 bases with up to 59. A base that was not read (`N`) is not known to be equal and uses up one of them. |
| `--header-pattern` | none | With `--chromosome`: count only records of the chromosome whose header matches this pattern, for example `Primary Assembly|alternate locus` to leave out the patches of an NCBI genome. The others of that chromosome are not searched; the log says how many there are. |

**Output**: the input rows with these columns added. They are empty for
a candidate that has no place near enough in what was read of the
genome.

| Column | Meaning |
|---|---|
| `genome` | The genome the place is in. |
| `genome_chromosome` | The chromosome of the place: `14`, `15`, `X`. Empty for a record that belongs to no chromosome. |
| `genome_record` | The record of the genome the place is on. Mostly the chromosome itself (`chr14`); for an alternate haplotype or a patch, its own name (`chr14_KI270846v1_alt`). |
| `genome_start`, `genome_end` | First and last base of the place on that record, counted from 1, as a genome browser writes them. |
| `genome_strand` | `+` if the candidate lies on the record as written, `-` if its reverse complement does. |
| `genome_distance` | Differences between the candidate and the genome there: mismatches, bases only in the candidate, bases only in the genome. 0 means the genome holds the candidate unchanged, apart from the bases `genome_unread` counts. |
| `genome_unread` | Bases of which nothing can be said, because the candidate or the genome has an N there. 0 is the usual case; a higher number means that `genome_distance` could be higher too, had these bases been read. |
| `genome_cigar` | The alignment along the genome: `=` equal, `X` different, `M` a pair with an N in the candidate or in the genome (neither equal nor different), `I` base only in the candidate, `D` base only in the genome. The bases under `X`, `I` and `D` add up to `genome_distance`, those under `M` to `genome_unread`. Of all alignments at that place the one with the fewest bases that are not equal (`X`, `I`, `D` and `M` together) is written, so without an `M` the one with the fewest differences there are. Of several, it is the one with the fewest differences, then the one with the fewest bases without a partner, with those bases together and as far to the left as they can stand. |
| `genome_sequence` | The bases of the genome at that place, written in the orientation of the candidate. |
| `genome_other_chromosome`, `genome_other_position` | The nearest place on any other chromosome: the chromosome, and the record with the first base of the place. Empty if there is none within `--min-identity`. |
| `genome_other_distance` | Its differences. The larger it is beside `genome_distance`, the clearer the candidate belongs where it was placed. Equal numbers mean that the candidate could lie in either place; the log warns about such candidates. |
| `genome_other_unread` | Its bases of which nothing can be said, as in `genome_unread`. |

With `--chromosome`, the candidates that are not kept are written to a
second file, `located.tsv.discarded.tsv`, with the same columns: where
each of them lies instead.

**Which regions of the named genomes are read**

Every one of the three assemblies was read through once and every place
noted that resembles a V or J allele of the heavy chain; places near
each other were joined into regions. Those are the heavy-chain locus at
the end of chromosome 14, with the D genes between its V and J genes,
and the places elsewhere that hold relatives of its V and J genes,
mainly on chromosomes 15 and 16. For GRCh38 they include the alternate
haplotype of the locus and the patches. Together they are two to four
million bases. What that means for a candidate of the heavy chain:

- A **V gene** finds its nearest place in the whole genome, although
  only those regions are fetched.
- A **J gene** finds its place in the locus. Places elsewhere were noted
  where they share three stretches of ten bases with a J allele; a more
  distant relative may lie outside the regions.
- A **D gene** finds its place in the locus. Relatives of the D genes on
  other chromosomes were not looked for when the regions were made: the
  orphan D genes of chromosome 15, for example, are read only as far as
  they lie beside a relative of a V or J gene. For a D gene an empty
  `genome_other_chromosome` therefore does not say that there is no
  other place.

To know the nearest place of a J or D gene in the whole genome, give the
genome as a file or as the address of its FASTA file.

Light-chain genes lie outside these regions. For them, name the stretch
with `--region`, or give the genome as a file or as the address of its
FASTA file, which is then read from start to end.

**Good to know**

- From a named genome, the search takes about ten seconds: some twenty
  small requests to the server and under a megabyte in all.
- A whole genome as FASTA is searched at about 60 million bases per
  second on two processor cores, which makes about a minute for a human
  genome. Candidates under 100 bases cost more, because for them a
  single shared stretch of ten bases makes a place worth looking at, and
  a genome has many such places by chance: a hundred of them bring the
  speed down to about a third. Read from the internet, a genome takes as
  long as the download of 900 MB on your connection.
- Sequences shorter than 30 bases are only found where the genome holds
  them unchanged, and a sequence as short as a D gene occurs in many
  places by chance. Look for short genes together with the bases around
  them: `-s sequence_with_flanks` takes the column of `discover alleles` that holds the
  gene with its surroundings.
- A gene that the genome does not hold is matched to its nearest
  relative, with a larger `genome_distance`. For most immunoglobulin
  genes that relative is on the same chromosome.
- **What is found for certain.** A place is found through ten bases in a
  row that it shares with the candidate: one such stretch for a
  candidate under 100 bases, three for a longer one. Count the tens in
  the length of the candidate: a candidate of 30 to 99 bases finds
  every place with one difference fewer than that (5 for 60 bases), a
  longer one every place with three fewer (26 for 296 bases), wherever
  the differences stand. Places with more differences, up to
  what `--min-identity` allows, are found unless the differences are
  spread so evenly that too few stretches of ten bases stay whole. The
  nearest place of an allele is far inside these limits; a distant
  relative on another chromosome may not be. Bases that were not read
  count here like differences.
- **Which place is the nearest.** The one with the fewest differences.
  Where bases were not read, the one where the smallest share of the
  bases that were read differs: the others are taken to differ as often.
  A gene with five unread bases and no difference is nearer than a
  relative of it with one difference; and 10 differences among the 247
  bases of a V gene that were read are not nearer than 11 in all 296.
  Among places that are equally near, the one on the
  chromosome named with `--chromosome` is taken; then the one with the
  fewest unread bases; otherwise the first in this order: the genome
  named first on the command line; the
  chromosomes in their usual order (the numbered ones by number, then
  those with a name, then the records that belong to none); the record
  whose name comes first (`chr14` before `chr14_KI270846v1_alt`); the
  lower position. The result does not depend on the order of the
  records in the file, nor on the number of threads.
- An `N`, in a candidate or in the genome, says nothing: paired with any
  letter it is neither a difference nor an agreement, but `M` in
  `genome_cigar` and one more in `genome_unread`. A genome has long
  stretches of `N`, and a candidate that shares only its first bases with
  what stands before one does not lie there: `--min-identity` asks for
  bases that are known to be equal, as a share of the whole length of the
  candidate. Any other letter that is not one of the four bases is
  the same only as itself. A candidate shorter than
  30 bases is found only where the genome holds every one of its bases,
  so one with an `N` is found nowhere. The command says how many
  candidates hold a letter other than A, C, G and T.
- With `--chromosome`, alternate loci and unlocalised pieces of the
  chromosome count as that chromosome, and the mitochondrion is the
  same whether a genome calls it `M` or `MT`.
  [How the chromosome is read from a record](inputs.md#genome).

---

## search nearest

Writes, for every read, the allele of a database it resembles most, with
the number of differences, the position of the match in the read and the
matching part of the read. No other software is needed. Options, columns
and method are described in [The built-in aligner](nearest.md).

```
immunediscover search nearest demux.tsv.gz IGHV.fasta hits.tsv.gz
```

---

## discover alleles

Finds sequences that resemble database alleles without being identical:
candidates for new alleles. Described in full in
[discover-alleles.md](discover-alleles.md); the evidence columns in
[evidence.md](evidence.md).

```
immunediscover discover alleles demux.tsv.gz IGHV.fasta novel.tsv -g V
```

Reads are compared with the alleles by immunediscover itself. BLAST+ can
still do it (`--assign-with blast`); that is the legacy way, kept to
repeat earlier analyses.

---

## discover dgenes

Finds D genes without relying on their sequence: it looks for the pattern
"recombination signal, short gene, recombination signal" in the reads.
The pattern is described by a hidden semi-Markov model (HSMM), which is
learned from the known D alleles present in your donors.
Use it when D alleles may differ too much from the database for
`discover alleles`.

The signals serve to find a gene. Which sequence a read shows, and
whether that sequence is new, is decided by the gene alone: the bases
between the two heptamers, compared with the known alleles. A gene whose
signals differ from the usual ones, or from those of the known genes, is
still found and keeps its name; reads that show the same gene between
different signals are counted together.

```
immunediscover discover dgenes demux.tsv.gz IGHD.fasta d_found.tsv.gz
```

| Option | Default | What it is for |
|---|---|---|
| `--train-min-count` | 10 | Minimum reads for a known D allele to be used for learning. |
| `--train-min-ratio` | 0.2 | Minimum ratio to the gene's best allele for a known D allele to be used for learning. |
| `--max-placement-doubt` | 0.3 | The most doubt about where the gene lies in a read (0 to 1; column `placement_doubt`). A read with more is left out. |
| `--min-signal-log-odds` | 1 | The least log-odds of the signals in a read (column `signal_log_odds`). A read below it is left out: at 1, a read that fits the signals of a D gene less than ten times better than random bases. The four signal parts are weighed together, so a gene with an unusual base in one of them is kept. Each of the two signals, before and after the gene, must by itself fit no worse than random bases ([why](#what-the-model-says-about-a-read)), or no worse than this limit when it is below 0: a large negative number, such as -1000, keeps every read. |
| `--min-gene-length`, `--max-gene-length` | 0 (10 and 70, or more) | Shortest and longest D gene looked for. Unless given, genes of 10 to 70 bases are looked for, and shorter or longer ones when the database has shorter or longer alleles: the D genes of the T cell receptor delta chain have 8, 9 and 13 bases. When the lengths given leave out known alleles, the command says how many. |
| `--min-heptamer-prob-pre`, `--min-heptamer-prob-post` | 0 (off) | Minimum probability the model gives the heptamer before and after the gene (columns `heptamer_prob_pre`, `heptamer_prob_post`). Off unless given: one unusual base brings a heptamer below 0.05, so such a threshold removes D genes whose heptamer differs from that of the known genes. |
| `-c`, `--min-count` | 10 | Minimum reads for a found D to be reported. |
| `-r`, `--min-ratio` | 0.2 | Minimum ratio to the gene's best allele for a found D to be reported ([what counts as one gene](#the-gene-a-found-sequence-is-held-against)). |
| `--max-reads` | 0 | Use only the first N reads. |

These numbers were chosen, not derived. On two made-up plates
(`scripts/check-genomic.py`), with a third of the human D genes left out of
the database at a time, all 25 are found again and nothing else is reported.
What an allele has to have to be learned from (3 to 40 reads, a ratio of
0.05 to 0.6), the doubt (0.1 to 0.7) and the log-odds (0 to 3) made no
difference to that. `--min-ratio` does. On the plate whose alleles are copied
very unequally the donors have 702 alleles with 20 reads or more, each counted
once for every donor that has it: 661 of them were found at 0.2, 701 at 0.1
and 597 at 0.4. The default misses no gene there, only some of its donors. To
know every donor, put what was found into the database and count with
[`search exact`](#search-exact), or give `--min-ratio 0.1`.

**Output**, one row per D sequence per donor, built like every table of
sequences ([Columns of the result tables](columns.md)):

| Columns | What they are |
|---|---|
| `well`, `donor`, `gene`, `allele_name`, `nearest_allele`, `sequence`, `db_distance` | [Identity](columns.md#identity). `sequence` is the D gene found. |
| `count`, `ratio` | [Counts](columns.md#counts). |
| `pre_nonamer`, `pre_spacer`, `pre_heptamer`, `post_heptamer`, `post_spacer`, `post_nonamer` | The recombination signals found on both sides. |
| `signal_log_odds` | Whether the signals of a D gene are there: how many times better the read fits the two heptamers and two nonamers of the model than bases drawn at random, as a power of ten (`--min-signal-log-odds`). See [below](#what-the-model-says-about-a-read). |
| `placement_doubt` | How unsure the model is about where the gene lies in the read, 0 to 1 (`--max-placement-doubt`). |
| `heptamer_prob_pre`, `heptamer_prob_post` | The probability the model gives the seven bases of the heptamer before and after the gene, 0 to 1: the product, over the seven positions, of how often the heptamers it learned from have that base there (`--min-heptamer-prob-pre`, `--min-heptamer-prob-post`). The usual heptamer scores highest; one unusual base lowers it several times. |
| `heptamer_logp_pre`, `heptamer_logp_post` | The natural logarithm of `heptamer_prob_pre` and `heptamer_prob_post`. |
| `log_path_prob`, `log_total_prob` | For diagnostics, natural logarithms: how many times more probable the read is with a gene at the place reported than drawn at random, and the same summed over every place tried. |
| `gene_count`, `donor_count`, `allele_share_of_gene`, … | [The plate](columns.md#the-plate). |
| `copies`, `evidence`, `relation`, `donors_seen`, `carriers`, `segregates`, `usual_parent_ratio` | [Evidence](columns.md#evidence). |
| `expected_errors_mean`, `expected_errors_median` | [Read quality](columns.md#read-quality), over the reads in `count`. |

A row is one sequence in one donor, whatever stands around it. The
signals of a row are those most of its reads show (of versions with as
many reads, the one whose bases come first in the alphabet), so a
misread base in a signal of one read does not end up in the table;
`signal_log_odds`, `placement_doubt` and the probabilities are those of
the read with these signals in which the place of the gene is clearest:
the least `placement_doubt`, and of reads with the same doubt the one
the model fits best. `allele_name`, `nearest_allele` and `db_distance`
come from `sequence` alone; of several alleles of the database that are
equally near, the first is named. The rows are ordered by donor, well,
gene, name and sequence, and the table is the same whatever the order
of the reads. A read that holds a letter other than A, C, G and T in the
gene or in a signal, its spacers included, shows no D gene: the gene or
signal is not found there, on either side of the gene, and its
heptamer and nonamer count for nothing in `signal_log_odds`. The command
says in how many reads with such a letter no D gene was found, whether
no place was found for a gene or the place found was left out by
`--max-placement-doubt` or `--min-signal-log-odds`.

**When there is nothing to learn from, or nothing found.** The model is
learned from the known alleles of the FASTA that the donors carry, with
at least `--train-min-count` reads in a well with the same signals. When
none reaches that, the command stops with an error that names the most
reads a known allele has, and writes nothing; lower
`--train-min-count`, or give more reads. When none of these has whole
signals in its reads, the command stops in the same way. A run that
learned the model and found no D gene that passes the thresholds writes
the model and a table with its header and no rows, and says so.

#### What the model is learned from

The model is asked what the signals of a gene look like that it has not
seen. For that, witnesses count only as far as they are independent:

- **A gene counts once, however many donors carry it.** The donors have
  its signals from one common origin, and a hundred of them say no more
  than one.
- **Genes of one origin count once together.** D genes were copied along
  the chromosome with what stands beside them: IGHD2-2, IGHD2-8, IGHD2-15
  and IGHD2-21 have nearly the same signals because they are copies, not
  because a D gene needs them. Genes whose signals, spacers included, are
  the same in three of four bases share one count. In the human heavy
  chain, genes of one family are the same in 80 in 100 bases or more, and
  genes of two families in 71 at most. The command says how many genes it
  learned from, and of how many origins.
- **The usual signal counts as one origin more**: the heptamer `CACAGTG`
  and the nonamer `ACAAAAACC`, which the enzyme that joins the genes
  prefers in every locus and every jawed vertebrate. A model that has
  seen two or three genes need not learn it from them.
- **The spacers count little.** Those of two families have hardly a base
  in common beyond chance, so a new family is not held against the
  spacers of the known ones.

Of every donor and gene, the two alleles with the most reads are learned
from, the second only with at least `--train-min-ratio` of the reads of
the first. The alleles of a gene, and the versions of its signals, share
the one count of the gene: by their reads in a donor, and donor by donor
alike.

To these counts a tenth of an example is added for every base at every
place of a heptamer or nonamer, three for every base of a spacer, and a
tenth for every length of a gene that is looked for: what no known gene
has is taken as rare, not as impossible.

**How well that works** was measured on the human D genes of the heavy
chain with the bases that surround them in the genome, each gene left out
of the database in turn as if it were new:

| What the model does not know | New genes found | With each gene as its own witness (0.15.0) |
|---|---|---|
| The gene itself | 25 of 25 | 25 of 25 |
| The gene and its whole family | 25 of 25 | 22 of 25 |
| All but six genes, drawn 20 times | 379 of 380 | 364 of 380 |

No known gene was lost. The settings were chosen on these genes, so the
D genes of the mouse, which had no part in the choice, are the fairer
judge: 10 of 10 left out one at a time, 8 of 10 with their family, and
134 of 140 when three are known (118 in 0.15.0). A new gene is missed
when one of its signals has little left of the usual one: the mouse genes
GAATACCTAC and GACTACCTAC where neither is known, and simulated genes in
which nearly half the telling bases of a signal are changed.

#### The gene a found sequence is held against

`ratio` is the reads of a sequence beside those of the best sequence of
its gene in the well. The gene is that of the nearest known allele, as
long as that is at most three bases away. A sequence further from every
known allele is of a gene that is not in the database: the nearest is
merely the least unlike, and how often that is read says nothing of the
new one. Such a sequence is held against the sequence with more reads
in the same well that is at most three bases from it, when there is
one; otherwise it is the best of its own gene, with a `ratio` of 1. The
column `gene` still names the gene of the nearest allele.

Three bases is where the alleles of one gene end: of the 42 pairs of
alleles of one gene among the human D alleles of KIARVA, 41 are at most
three bases apart.

#### What of the signals is used

A recombination signal is a nonamer, a spacer of 12 or 23 bases and a
heptamer. The spacers of the D genes of a locus are alike: 12 bases on
both sides in the heavy chain, 12 before and 23 after the gene in the T
cell receptor beta and delta loci. The command works out the lengths from
the reads of the known genes ([The recombination signal](#the-recombination-signal)),
takes on each side the one most of them show, and says which. Where the
reads show none, because they end before the nonamer or no known gene has
one there, 12 bases are taken, and a warning says so. Known genes
whose reads show another length are named; they are of another locus,
and need a FASTA and a run of their own. The model holds all three parts
on both sides of the gene, and uses them for two things:

- **Where the gene lies in a read** is decided by everything: the bases
  of nonamers, spacers and heptamers, and the length and bases of the
  gene. The bases of the read beside them count as random ones, so that a
  long gene and a short one are held against each other fairly. Of all
  places the row of parts could lie at, the best is reported.
- **Whether the read holds a D gene at all** (`signal_log_odds`) is
  decided by the two heptamers and the two nonamers alone, each pair
  a spacer apart. The length of a spacer counts, its bases do not,
  except that a spacer with a base that was not read makes the signal
  count for nothing.

#### What the model says about a read

The model answers two questions about a read, and they are different
questions.

**Are the signals of a D gene there?** `signal_log_odds` holds the two
heptamers and the two nonamers of the model, a spacer and a gene
apart, against bases drawn at random. It is a power of ten: 0 means the
read fits the signals as well as random bases do, 3 a thousand times
better, 12 a million million times better; below 0 it fits random bases
better. A base that no known gene shows at its place costs about 2
beside the usual one when genes of ten origins are known, and more with
more. The spacers and the
gene itself do not count: they differ from one D gene to the next, the
model knows them only from the known genes of the plate, and a gene that
is not among those would be held against them.
Reads below 1 are left out (`--min-signal-log-odds`); the command says
how many were kept. On the example plate the D genes have 10 to 13, so a
gene with an unusual base in a heptamer stays well above 1, while reads
of other genes lie below. The human D genes with the signals they have in the
genome, each left out of the database in turn, have 3.7 or more. At 0
instead of 1, reads of other places were taken for D genes four times as
often or more ([how that was measured](#what-the-model-is-learned-from)).

A gene lies between two signals, and one that fits well could make up in
this number for bases on the other side that are no signal: in a read
that ends within a signal, or in which a D gene is already joined to a J
gene. So the two signals are asked one by one as well, at the place
reported: the heptamer and the nonamer of each must fit no worse than
random bases. Of 300 simulated reads of unknown genes that show one
signal and random bases for the other, 10 give a sequence. The price is
that a gene one of whose signals has changed beyond recognition is not
found.

**Where does the gene lie?** The model tries every place for the gene
and its signals in the read. `placement_doubt` is the share of what it
makes of the read that falls on other places than the one reported:
`3e-21` means there is practically one way to read the read, 0.4 that
other places are nearly as good. It says nothing about whether a D gene
is there: a read of a V gene also has one best place, and little doubt
about it. That is left to the log-odds and the counts.


**Output** `<output>.model.tsv` (for `d_found.tsv.gz`: `d_found.tsv.model.tsv`),
the model the reads were searched with, as it was learned in this run.
[The web app draws it](web-app.md#the-model-of-d-genes).

| Column | What it holds |
|---|---|
| `part` | The part of the model: the six signal parts, named as the columns above (`pre_nonamer` … `post_nonamer`), `gene`, or `gene_length`. |
| `position` | For a signal part, the position in it, from 1. For `gene_length`, the length. Empty for `gene`. |
| `A`, `C`, `G`, `T` | How often each base stands at the position, among the known D alleles the model learned from (shares that add up to 1). For `gene`: the shares of the bases anywhere inside the genes. |
| `probability` | For `gene_length`: the share of the known D genes with this length. |
| `examples` | The number of known D genes with their signals in the reads that the model was learned from. |

---

## analyze chimera

Tells which of the reported sequences are chimeras. While the DNA of a
well is amplified, a copy of one sequence is sometimes left unfinished
and then finished on another sequence. The result starts like the first
and ends like the second. It is made in the well, it is not carried by
the donor, and it can be taken for a new allele.

```
immunediscover analyze chimera novel.tsv.gz judged.tsv
```

- `novel.tsv.gz`: the sequences per donor, for example the result of
  `discover alleles` (columns `donor`, `allele_name`, `sequence` and
  `count`; `well` is used when it is there).
- `judged.tsv`: where to write the table with the answers (`.gz` is
  added).

Every row needs a donor, a name and a sequence, and in `count` the
number of reads of its sequence: a whole number of nought or more
(`20`, or `20.0`). A row with an empty cell there, or with text or a
fraction, is refused with the file, the line and the column, before
anything is computed. With `--indices`, `well` is checked the same way
before anything is computed: it must be the number of the row of the
well in the index sheet.

**Wells, donors and rows.** A chimera is made in a well, from what is
in that well. The two sequences it could be joined from are therefore
looked for in the well of the row, and reads are compared there. A
table without the column `well` is read as one well for every donor.

- Where donors are counted, a donor is a name in `donor`: a donor that sits in
  two wells is one donor.
- A sequence that has several rows in a well is one sequence there, with
  the reads of the row that has the most (`count`) and the name of that
  row. A table has such rows when `discover alleles` was run with
  `--flank-variants` above 1, one row for every version of the bases
  next to the sequence, or when a sequence goes by two names. Every one
  of these rows gets the same answers.
- The order of the rows decides nothing. Of two sequences with the same
  reads that fit alike, the one whose name comes first is taken.

| Option | Default | What it is for |
|---|---|---|
| `--min-overlap` | 10 | Bases the two sequences must have in common where they are joined. Copying changes from one fragment to another only where the two are alike. |
| `--max-parent-ratio` | 0.25 | The most reads a chimera has beside the rarer of its two sequences, as a share. Up to this share the sequence can be a chimera, with twice the share or more it is none, between the two it is unclear. |
| `--error-rate-from-plate` | off | Take the mutation rate of the model of question 4 from the errors of the plate, instead of the rates CHMMera estimates for each sequence. See [the error rate of the plate](#the-error-rate-of-the-plate). |
| `--min-probability` | 0.5 | The least probability of being a chimera that the bases of a sequence must give (question 4 below). A sequence below it that is a chimera by the other three questions is unclear. With 0 the bases are not asked. |
| `--indices TABLE` | none | The [index sheet](inputs.md#index-sheet-which-indices-belong-to-which-donor) of the plate. With it the table also says, for every row, whether its reads could have come from another well, and question 2 below leaves out a donor whose few reads could have. See [reads from other wells](#reads-from-other-wells). The table of sequences must then have the column `well`. |

**How the answer is reached**

Four questions are asked of every sequence, in this order.

1. *Is it built like a chimera?* In a well, the sequence must be
   identical to one sequence from its first base up to some base, and
   identical to another sequence from some base to its last, and the two
   stretches must share at least `--min-overlap` bases. Both of these
   sequences must have more reads in that well than the sequence
   itself: a chimera is made from them. They may be alleles of the same
   gene or of different genes. A sequence with a base that neither of
   the two has at its place is not built like a chimera. Where several
   pairs fit, the pair whose rarer sequence has the most reads is
   taken, since chimeras form from what there is the most of; how long
   the shared stretch is decides only between pairs with the same
   reads. This matters when two alleles of a gene fit alike: beside an
   allele with 1000 reads, one with 60 is not what a chimera with 40
   reads was made from, though it may fit a few bases further.
2. *Do all its donors have the two sequences?* A chimera is made in a
   well from what is there. If one donor has the sequence in a well
   without two such sequences, the sequence exists on its own, and the
   answer is `no`. But a few reads can also have come from another
   well, with the chimera ready made. A donor whose reads there are at
   most a tenth of those another well has of the same sequence is
   therefore looked at more closely:
   - With `--indices`, it is left out when such a well shares an index
     with its well or lies beside it: its reads can have come from
     there. When none does, it counts like any other donor, and the
     answer is `no`.
   - Without `--indices` this cannot be told. When the other donors all
     say chimera, the answer is `unclear` and not `yes`, and the reason
     says that the index sheet would decide.

   The reason names the number of donors that were left out. A donor
   with more reads than that decides as before, whatever the sheet
   says.
3. *How many reads does it have beside them?* A chimera is a
   by-product. Its reads are divided by the reads of the rarer of the
   two sequences, in every donor that has both, and the median is
   taken. A donor in two wells gives one number, that of the well in
   which the sequence has the most reads. With twice
   `--max-parent-ratio` or more the answer is `no`, because that is as
   much as an allele has; between `--max-parent-ratio` and twice that
   it is `unclear`.
4. *Do its bases say chimera?* A sequence can be built like a chimera
   without being one. Take a sequence that differs from an allele at a
   single base. If another sequence of the well has that base at that
   place, the sequence is the start of the allele joined to the end of
   the other sequence, and question 1 is answered with yes. But one
   error made while the allele was copied or read gives the very same
   sequence. A sequence that has three bases of one allele followed by
   three bases of another is a different matter: three errors that give
   exactly the bases of the other allele do not happen by chance. This
   is weighed with the model of CHMMera (below), which gives the
   probability that the sequence is a chimera, from its bases alone.
   From `--min-probability` on the answer is `yes`; below it the answer
   is `unclear`, and the reason says how few bases part the sequence
   from the nearest of the two. With the mutation rates of CHMMera, a
   sequence that is a single base from one of the two is `unclear`
   whatever the probability: one error of copying gives the same
   sequence, and the probability of the model for it rises with the
   distance between its base of the one and its base of the other,
   past one half where the two lie about 150 bases apart, which tells
   nothing of how it was made. With `--error-rate-from-plate` the
   probability decides for such a sequence too
   ([the error rate of the plate](#the-error-rate-of-the-plate)).

The order matters, because alleles of one gene differ in few bases and
share the positions in which they differ. Being built like a chimera is
therefore common among real alleles: of the 561 IGHV alleles of KIARVA
1.0.0, 230 are the beginning of one other allele of their gene joined to
the end of another. Question 1 alone would call them all chimeras.
Questions 2 and 3 are what tells a chimera from an allele: where the
sequence is found on the plate, and how much there is of it. Question 4
tells a chimera from an error, where the bases can tell.

**The probability from the bases**

The probability of question 4 is computed with the hidden Markov model
of CHMMera (Chernyshev, Stålmarck, Corcoran, Karlsson Hedestam and
Murrell, 2025). The model reads the sequence base by base as a copy of
one of a set of reference sequences. At every base the copy either goes
on along the same reference or changes to another one, and a base that
differs from the reference is a mutation. How often each reference is
copied with a mutation is estimated from the sequence itself. The
result is the probability that the copy changed reference at least
once. A base that was not read (`N`, or any letter but A, C, G and T),
in the sequence or in a reference, says nothing: it is neither a
mutation nor a base copied right. The same holds for question 1, where
such a base parts the sequence from no other, and for the bases that
part a sequence from the nearest of the two.

CHMMera takes a database of alleles as its references. Here the
references are the sequences that have more reads than the sequence in
the same well: those are what a chimera can have been made from in
that well. The probability is computed in every donor in which the
sequence is built like a chimera (for a donor in two wells, in the well
with the most reads of it), and the median is reported. The
settings are those of CHMMera: a chimera has a probability of 0.02
before the bases are looked at, and the mutation rate starts at 0.05
per base.

The model was made for sequences of B cells, which carry mutations of
their own. It estimates the mutation rate of every reference from the
one sequence, after adding 2 changed bases among 12 to its count. The
sequences here carry only errors of copying and reading, which are
rarer than that. The model therefore accepts a changed base readily,
and its probability for a sequence one or two bases from an allele is
low even when the sequence is a chimera. That is why a low probability
makes the answer `unclear` and never `no`. The option
`--error-rate-from-plate` puts the error rate of the plate in the place
of these estimates.

#### The error rate of the plate

How much a single changed base explains depends on how often a base is
changed. With `--error-rate-from-plate` that rate is measured once, on
the plate, and used for every sequence and every reference.

The measurement uses the sequences of the table that differ at exactly
one base from a sequence with more reads in the same well, that have at
most `--max-parent-ratio` of its reads, and that could not be two
sequences of the well joined that are no such copies themselves. These
are copies with one error. The last condition is there because a chimera
of two alleles that are nearly alike often differs from one of them at
one base too, and has many more reads than an error at that base: 154
such chimeras on a simulated plate made the rate thirty times too high.
Whether a sequence could be a join is told by its bases here, whatever
its reads, so leaving it out does not bias the rate. If one particular
wrong base is made at a rate *r* per read, a sequence with *n* reads has
about *n* × *r* reads of each such copy.

The table holds only the copies that reached the limits of reporting,
and those are the ones that chance made large. Their reads, taken as
they are, would put the rate too high. Each copy is therefore read as a
count that is known to have reached the fewest reads with which the
table would hold it, and *r* is the rate under which the copies of the
table are most likely (maximum likelihood for a Poisson count cut off
from below). Three wrong bases can stand at a place, so the share of
wrong bases *m* follows from (*m* / 3) / (1 − *m*) = *r*. This *m* is
the mutation rate of every reference in the model.

**The fewest reads a copy needs** follow from the two kinds of limit a
table is made with. `discover alleles` reports a sequence from a number
of reads on (`--min-count`), and from a share of the reads of the most
abundant sequence of its gene in the well on (`--min-ratio`). Under the
second, a copy beside an allele with 4,000 reads needs 400 reads with
the usual 0.1, not 5. Both limits are read from the table itself: no
row lies below them, so the smallest `count` and the smallest `ratio`
of the table are the limits, or lie just above them. A copy then needs
the larger of the two: the smallest count, or the smallest share times
the reads of the most abundant sequence of its gene in its well.

- Where the table has `full_count` and `full_ratio`, which have limits
  of their own (`--min-full-count`, `--min-full-ratio`), the rate is
  measured on those reads. A copy is then used only when these reads
  pass the limits of both kinds of count by themselves. One that does
  not is in the table because of its other reads, and is left out.
- The limits are those of the whole table. A table put together from
  runs with different thresholds has the lowest of them, which is too
  low for the rows of the other runs and puts the rate too high: use
  the table of one run, or of runs with the same thresholds.

A table that does not show its limits is refused, and the message says
what to do:

- A table without the column `ratio` needs the column `gene`, from
  which the shares are worked out (the same holds for `full_ratio`
  beside `full_count`). With neither, the limit on the share is not
  known, and without it the rate comes out too high: twice too high on
  a made-up plate whose sequences were reported from a twentieth on.
- A table made with `--absorb-errors` (it has the column
  `absorbed_reads`). There, most copies with one error were counted
  with the sequence they are copies of, and the few that are left say
  nothing of how often a base is copied wrong. Make the table without
  that option, or run without `--error-rate-from-plate`.

What else to know:

- The rate is written to the messages of the run and to the column
  `chimera_error_rate`.
- At least 30 copies with one error that have the reads they need are
  required. With fewer the rate is not measured, the run says so, and
  the rates of CHMMera are used. A table made with the usual thresholds
  of `discover alleles` holds few such copies: a copy would need a
  tenth of the reads of its allele. To measure the rate, make a table
  with a low `--min-ratio`, such as 0.005.
- The lower the error rate, the more a single base of another sequence
  counts. On a plate with few errors, sequences that are one base from
  an allele can reach probabilities around one half and fall on either
  side of `--min-probability`, chimeras and errors alike. To keep them
  `unclear`, raise `--min-probability`, for example to 0.9; sequences
  with two or more bases of each sequence stay above that.
- The measurement takes the errors as equally likely at every place. A
  place where errors are frequent raises the rate.

If you use the answers of this command, cite: Chernyshev M, Stålmarck
A, Corcoran M, Karlsson Hedestam GB, Murrell B. Detection of PCR
chimeras in adaptive immune receptor repertoire sequences.
*Bioinformatics* 2025;41(11):btaf576.
[doi:10.1093/bioinformatics/btaf576](https://doi.org/10.1093/bioinformatics/btaf576)

**Output**: the input rows with these columns added.

| Column | Meaning |
|---|---|
| `chimera` | `yes`, `no` or `unclear`: one answer for the sequence, the same in all its rows. |
| `chimera_reason` | A sentence that says what the answer rests on, with the numbers. |
| `chimera_in_donor` | The answer for the well of this row alone. A sequence that exists on its own (`chimera` is `no`) can still be a chimera in the wells that have its two sequences; there this column says `yes`. |
| `chimera_start`, `chimera_end` | The sequence it starts like and the sequence it ends like, by name. Empty for a sequence that is never built like a chimera. |
| `chimera_overlap` | The bases between the two parts in which the two sequences are alike. |
| `chimera_overlap_first`, `chimera_overlap_last` | The first and the last base of that stretch, counted from the first base of `sequence`. Before the first, the sequence is like `chimera_start` alone; after the last, like `chimera_end` alone. When the two parts only touch, the first is one more than the last: the join lies between these two bases. |
| `chimera_start_differences`, `chimera_end_differences` | Where `sequence` differs from the sequence named in `chimera_start` and from the one named in `chimera_end`, by position in each, written as in `db_differences`. A chimera differs from the one it starts like only after the stretch, and from the one it ends like only before it. |
| `chimera_donors` | Donors that have the sequence together with two sequences it could be joined from, in every well in which they have it. Donors, not rows: a donor is counted once. |
| `chimera_other_donors` | Donors that have the sequence in a well without two such sequences, those included whose few reads can have come from another well. |
| `chimera_parent_ratio` | Its reads beside those of the rarer of the two: the median over the donors of `chimera_donors`. |
| `chimera_probability` | The probability, from its bases alone, that it is a chimera of sequences with more reads in the well (0 to 1): the median over the donors of `chimera_donors`. Empty for a sequence that is never built like a chimera. |
| `chimera_error_rate` | Only with `--error-rate-from-plate`: the share of wrong bases measured on the plate, which the probabilities rest on. The same in every row; empty when the plate has too few copies with one error, or all of them could be two sequences of their well joined, and the rates of CHMMera were used. |

**Good to know**

- The command sees the sequences that are in the table. A sequence it
  could be joined from that was left out of the table by a threshold
  counts as missing. With the usual thresholds of `discover alleles`, a
  chimera with a few percent of the reads of its alleles is not in the
  table at all; the ones that are reported are those of wells with few
  reads, or of plates amplified for many cycles.
- A sequence that differs in a single base from a sequence with more
  reads can be built like a chimera by chance, when another sequence of
  the well has that base. Its bases cannot tell a chimera from an
  error of copying or reading, so it is `unclear` (unless
  `--error-rate-from-plate` or `--min-probability 0` is given), and its
  reason names the sequence and the number of bases. Either way it was most likely
  made in the well: it has few reads, and it is never found without the
  sequence it is so close to.
- Two alleles that differ at one or two bases have chimeras that are a
  single base from one of them. These are `unclear` for the same
  reason, also when they are found in many donors.
- Nothing is removed. To leave out the chimeras, filter the table on
  the column `chimera`.

#### Reads from other wells

A few reads of a sequence in a well need not have arisen there. Reads
get into the count of another well in two ways. The reads of a plate are
sequenced together and told apart by the two indices at their ends. A
read that carries one index of its own well and one of another well is
given to the well with that pair of indices, if the sheet has one. And
liquid can pass between wells that lie beside each other on the plate.

With `--indices` every row of the table is held against the other wells
that have the same sequence:

```
immunediscover analyze chimera novel.tsv.gz judged.tsv --indices indices.tsv
```

```
Reads from other wells: of 812 rows, 96 have a sequence of which another well has at least 10 times the reads; in 71 of them such a well shares an index with the well of the row or lies beside it
```

A well can have given reads to the well of a row when it has at least
ten times the reads of the sequence and one of three things holds: it
has the same forward index, it has the same reverse index, or it lies
beside it on the plate (the eight wells around a well, on the same
plate). The reads of a sequence in a well are its `count`, taken once:
a sequence with several rows in a well, one for every version of the
bases next to it, has the same `count` in each, and the rows are not
added up. Four columns are added; they are described under
[the wells of a sequence](columns.md#the-wells-of-a-sequence).

The wells are numbered along the rows of the sheet: row 1 is well 1,
and a plate has 8 rows of 12 wells, filled row by row. A sheet in
another order puts the wells in the wrong places, and what lies beside
what is then wrong, while shared indices are still right. On a plate
where every well has a forward and a reverse index of its own, no two
wells share an index, and reads can only have come from a well beside.

The answer to it is used in question 2 of the chimeras: a donor whose
few reads of a sequence can have come from another well does not show
that the sequence exists on its own.

The sheet has to be the one the reads were demultiplexed with. The
command compares it with the table and stops when a well of the table has
another donor than the row of the sheet, or no row: with the sheet of
another plate, wells would be tied to each other that never met. The
wells of two plates are both numbered from 1, so a table put together
from several plates cannot be held against one sheet; judge the plates
one at a time.

## analyze genotype

Decides per donor and gene whether the donor is homozygous or
heterozygous, from a table of alleles with counts (normally the output of
`search exact`).

```
immunediscover analyze genotype exact.tsv.gz genotypes.tsv
```

| Option | Default | What it is for |
|---|---|---|
| `--donor-column` | donor | Column with the donor. |
| `--allele-column` | allele_name | Column with the allele name. |
| `--gene-column` | gene | Column with the gene. |
| `-c`, `--min-count` | 5 | Alleles with fewer reads in the donor are ignored. |
| `-r`, `--min-ratio` | 0.1 | Minimum reads of the second allele relative to the first for the donor to be called heterozygous: the `ratio` as it is written, to three decimals. |
| `--max-missed` | 0.01 | A donor with one allele is called homozygous only if the chance that a second one was missed is at most this; else it is `undecided`. |
| `-f`, `--novel-fasta` | none | FASTA of new alleles; marks them in the result (`novel_1`, `novel_2`). |

**What an allele of a donor is.** One sequence, with all the reads the
donor has of it. The table may hold it in several rows:

- **Its reads are its `count`**: every read that shows the sequence in
  the well, whatever stands next to it. A table made with
  `--flank-variants` above 1 has a row for every version of the bases
  next to a sequence, each with the same `count`. These rows are one
  allele, and its reads are taken once. `full_count`, the reads of one
  such version, is not used: the versions of one allele are not two
  alleles.
- **A donor in two wells has the reads of both.** The `count` of the
  sequence is taken once for each well and added up.
- **Alleles are told apart by `sequence`.** A sequence that the table
  holds under two names is one allele, named as in the row with the
  most reads. In a table without the column `sequence`, or where it is
  empty, alleles are told apart by their names.
- **Names are written as the table has them.** Nothing is added to
  them. Where the table gives two different sequences of a donor one
  name, they are two alleles and the result shows the name twice; the
  command warns and names the first such donor and gene.
- `--min-count` is asked of these reads, and two alleles with the same
  reads stand in the order of their names, so the order of the rows
  decides nothing.
- **Every row needs its reads.** `count` must hold a whole number of
  nought or more (`20`, or `20.0`). A row with an empty cell there, or
  with text or a fraction, is refused with the file, the line and the
  column, before anything is computed.

**One allele is not enough for `homozygous`.** An allele is seen only
from `--min-count` reads on. A donor with 7 reads of one allele may well
have 4 of another, which the table does not hold. The command therefore
works out the chance of that, `second_missed`: that a second allele has
fewer than `--min-count` reads when the first has those it has, if there
are two reads of the second for every three of the first (the alleles of
a donor are not copied equally well). With 5 reads for `--min-count` the
chance is 0.73 for a donor with 5 reads of its one allele, 0.28 with 10,
0.013 with 20 and below 0.01 from 21 on. Above `--max-missed` the donor
is `undecided`. With `--max-missed 1` every donor with one allele is
called homozygous.

The two reads for every three are an assumption, and an allele copied worse
than that is missed more often than `second_missed` says. On made-up plates
of five kinds of genes, 4 of 5,121 homozygous donors were heterozygous when
the alleles were copied about equally, and 28 of 2,732, one in a hundred,
when they were copied very unequally. The column `copies` helps: near 1, one
of the two may be missing.

**Two genes under one name.** The primers can read a gene that the
database lacks: a pseudogene, or a copy that lies elsewhere. Its reads go
to the gene nearest to it, in every donor, and that gene then looks
heterozygous in nearly all of them, or as if it had three alleles. The
command compares, for every two alleles of a gene, how many donors have
both with how many would if every chromosome had one of them, and warns
when there are far more: [the same test](#two-alleles-of-one-gene-in-the-same-donors)
as in `analyze haplotypes`, with a stricter limit (a q-value of 0.001 and
not 0.05), so that one plate in a thousand gives the warning by chance.
The genotypes of the genes it names are not to be relied on until the
sequence has a name of its own.

**DNA of cell lines.** A line of B cells has lost genes on one or both
chromosomes, and a donor with two alleles can show one. The command warns
when donors of the plate lack genes the way such cells do
([DNA from cell lines](cell-lines.md)).

This holds for what the reads can tell. A second allele that is copied
far worse than the first, or that is not in the database the search was
given, is missed with any number of reads. `--min-count` should not be
below that of `search exact`: what the search left out for want of reads
is not in the table, and a lower number here would take it for seen.

**Output**, one row per donor and gene, in the order in which the table
first names them:

| Column | Meaning |
|---|---|
| `donor`, `gene` | Donor and gene. |
| `genotype` | `homozygous` (one allele passes, with reads enough to have seen a second), `undecided` (one allele passes, with too few reads to tell), `heterozygous` (two) or `more than two alleles`. One allele is also what a donor shows who lacks the gene on one chromosome, and one whose other allele is not in the database, such as a new allele that no second donor has (`table to-fasta --min-donors 2` leaves it out): `copies` is then near 1 and not near 2. More than two point to a duplicated gene, to reads from another well, or to an error that passed. |
| `allele_1`, `allele_2` | The two alleles, most reads first; of two with the same reads, the one whose name comes first (`allele_2` is empty where one allele passes). |
| `count_1`, `count_2` | Their reads in the donor, as described above. `count_2` is that of the allele with the second most reads, also when only one is called. |
| `share_1`, `share_2` | Their shares of `total_count`. |
| `ratio` | `count_2` / `count_1`, to three decimals. The call is made on this number as it is written: with `--min-ratio 0.1`, a donor with 299 reads beside 3000 (0.0997, written 0.1) is heterozygous. The reads of a third allele are held against `--min-ratio` in the same way. |
| `second_missed` | Where one allele passes: the chance that a second one was missed for want of reads, as described above, to four decimals. Empty for two alleles or more. |
| `total_count` | The reads of all alleles of the gene in the donor that have at least `--min-count`. |
| `other_alleles` | Every allele of the gene in the donor with at least `--min-count` reads that is neither `allele_1` nor `allele_2`, most reads first: where one allele is called, the allele with the second most reads as well. More than two alleles that pass `--min-ratio` are a sign of a duplicated gene or of contamination. |
| `copies` | How many copies of the gene the donor has: the `copies` of the alleles with at least `--min-count` reads together, of a donor in several wells the mean of the wells, to one decimal. About 2 where both chromosomes have the gene. A `homozygous` donor with about 1 has it on one chromosome only, or carries a second allele that was not looked for: one that is not in the database, for example a new allele left out because a single donor has it. It is an estimate from the depth of the plate ([Evidence](columns.md#evidence)) and does not enter the call. Empty where the number of an allele is not known; the column is there only when the input has one. |
| `novel_1`, `novel_2` | Only with `--novel-fasta`: whether `allele_1` and `allele_2` are in it, under any of the names the table gives them. `novel_2` is empty where `allele_2` is. Without `--novel-fasta` the two columns are not written, since which alleles are new is then not known. |

---

## analyze haplotypes

Works out which alleles of neighbouring genes are inherited together on
one chromosome, from the alleles found in every donor.

```
immunediscover analyze haplotypes alleles.tsv.gz haplotypes.tsv
immunediscover analyze haplotypes alleles.tsv.gz haplotypes.tsv --blocks-output blocks.tsv
immunediscover analyze haplotypes alleles.tsv.gz haplotypes.tsv \
    --donors-output donors.tsv --pairs-output pairs.tsv --same-gene-output same-gene.tsv
```

```
Loaded 1295 rows: 92 donors, 10 genes, 24 alleles
Stretches of two genes or more: 3, of 2 to 5 genes, with 9 of the 10 genes. Haplotypes on 4 chromosomes or more: 15; they account for 0.97 to 0.98 of the chromosomes of a stretch
Blocks of alleles that are inherited together, on 4 chromosomes or more: 4
```

Genes that sit close together on a chromosome are usually passed on from
parent to child as one piece. The command finds these pieces and what
they look like in your cohort. It uses three terms:

- A **haplotype** is what a single chromosome carries over a run of
  neighbouring genes: one allele of each gene, or none where the gene is
  missing from that chromosome.
- A **stretch** is a run of neighbouring genes that is inherited as one
  piece, so that the chromosomes of the cohort carry only a handful of
  different haplotypes of it.
- A **block** is a set of alleles of different genes of a stretch that
  are inherited together: the part of a haplotype that holds, whatever
  the chromosome carries at the other genes.

The result lists every stretch, the haplotypes found for it, and how
many chromosomes of the cohort carry each one. The blocks
(`--blocks-output`) answer the question that usually matters: which
alleles are inherited together, on how many chromosomes, and how well do
the donors support it?

### The model

The command rests on a short description of how the data come about.
Everything it reports is that description turned around: given what was
found in the donors, what do their chromosomes most probably look like?

**What the data are.** For every donor, the alleles that were found: of
each gene none, one or two, and now and then more. Nothing in the data
says which allele sits on which of the donor's two chromosomes.

**How the data arise.** The model tells the story in three steps.

1. **The cohort has a pool of haplotypes.** Over a stretch of
   neighbouring genes, the chromosomes of a population are copies of a
   limited number of haplotypes. Each haplotype names one allele for
   every gene of the stretch, or "no allele" where the gene is absent
   from the chromosome. A chromosome either carries a haplotype that
   others carry as well, the more readily the more of them do, or brings
   a new one.
2. **Each donor draws two chromosomes**, one from each parent,
   independently of each other.
3. **Each allele on those chromosomes is found, or now and then
   missed.** An allele that is there is usually found, and is missed
   with a small probability (`--missed`, 3 in 100 by default), for
   example in a well with few reads. An allele on both chromosomes is
   found once, and is missed only when both copies are, which has the
   chance of one times itself (0.03 × 0.03).

**Why this suits these data.** Each step stands for something that is
true of this kind of experiment:

- The reads give the alleles of a donor without their chromosomes. Step
  2 says exactly what is lost, so it can be reasoned back.
- In the immunoglobulin loci, genes are often missing from a chromosome.
  Because "no allele" is part of a haplotype in step 1, a deletion is
  inherited together with the alleles around it, like any allele.
- A well with few reads lacks alleles that the donor has. Step 3 lets
  the model explain such a donor by a missed allele, where otherwise it
  would have to invent a haplotype for that donor alone.
- Neighbouring genes are inherited together, so a few haplotypes cover
  most chromosomes. That is what step 1 says: a haplotype others carry
  comes cheaply, a new one at a price.
- New haplotypes do arise, when two chromosomes are put together anew or
  when an allele is new. A donor can so have a haplotype that nobody
  else in the cohort has, and the model has to be able to say so.

**The likelihood.** The model puts a number on how probable the whole
cohort is, given what every chromosome carries. It has three parts, and
they are multiplied:

```
P(cohort) = P(list of haplotypes)        what the different haplotypes are
          × P(chromosomes | list)        which chromosome carries which
          × P(alleles found | carried)   finding and missing
```

- **The list.** A haplotype that is new to the list is written gene by
  gene. At every gene, it goes on as the haplotypes do that are already
  on the list and stand at the same allele of the gene before:

    ```
    P(allele x | allele w of the gene before)
        = (haplotypes on the list with w and then x  +  share(x))
        / (haplotypes on the list with w             +  1)
    ```

    `share(x)` is how common the allele is among all chromosomes. A
    chromosome put together from two known haplotypes follows the one,
    then the other, and is improbable at one place only. A haplotype
    that follows none is improbable at every gene.
- **The chromosomes.** Take the chromosomes one after the other. After
  *n* of them, the next carries a haplotype that *m* of them carry with
  the probability *m* / (*a* + *n*), and brings a new one with *a* /
  (*a* + *n*). How readily new ones come, *a*, is not set: the model
  adds up over every value it can have, so that a cohort with many
  different haplotypes is taken to have more of them.
- **What was found.** A factor `--missed` for every allele that is there
  and was not found, and 1 − `--missed` for every one that was.

(In the language of statistics: a Dirichlet process whose concentration
is integrated out, over a base measure that is a Markov chain along the
genes.)

This one number decides everything in the command: which haplotypes
there are, what each donor carries, which readings are worth following,
and where a stretch ends.

**From the cohort to each donor.** Nobody can go through everything the
donors may carry together. The command samples it. It gives every donor
a reading, that is, a pair of haplotypes, and goes through the donors
again and again. Each time a donor is given one of its possible
readings, drawn by how probable the readings are with what all *other*
donors have at that moment. In between it goes through the haplotypes in
the same way and redraws each at one gene after the other, for all who
carry it at once. After a while the readings of a donor turn up as often
as they are probable, and their mean over the rounds is the
`probability` of the result. (This is Gibbs sampling.)

Two things follow. A donor is never evidence for its own reading: what
speaks for a haplotype is that others carry it. And of two readings that
are about as probable, a missed allele or a haplotype nobody else has,
say, neither is reported as sure.

The sampling is done four times, each begun elsewhere, and goes on until
the four agree: until for no donor more than a tenth of the probability
lies elsewhere in one of them than in the mean of all. A stretch in
which they do not agree after 16,000 rounds, or in which a donor fits
more than 1,000 readings worth following, has not settled. The command
then says so, and `stretch_settled` is `false` for that stretch: the
cohort allows more than one account of it, and its numbers are
approximate. The random numbers are the same in every run, so the same
table gives the same result.

### An example

Take two neighbouring genes, A and B, and a donor in whom A\*01, A\*02,
B\*01 and B\*02 are all found. There are two ways this can have come
about:

| | One chromosome | The other chromosome |
|---|---|---|
| Reading 1 | A\*01 with B\*01 | A\*02 with B\*02 |
| Reading 2 | A\*01 with B\*02 | A\*02 with B\*01 |

Looking at this donor alone, nothing favours one reading over the other.
The rest of the cohort does. A donor in whom only A\*01 and B\*01 are
found can be read in one way only: both chromosomes carry A\*01 with
B\*01. Donors like this show which haplotypes are in the pool, and how
common each of them is.

Suppose the pool turns out like this:

| Haplotype | Share of all chromosomes |
|---|---|
| A\*01 with B\*01 | 50% |
| A\*02 with B\*02 | 40% |
| A\*01 with B\*02 | 5% |
| A\*02 with B\*01 | 5% |

These are the shares among the other donors. Reading 1 needs two common
haplotypes to meet in one donor, which happens in 2 × 0.50 × 0.40 = 40%
of donors. Reading 2 needs two rare ones, which happens in
2 × 0.05 × 0.05 = 0.5% of donors. (The factor 2 is there because either
haplotype can come from either parent.) Reading 1 is therefore 80 times
more probable than reading 2: for this donor, the probability of
reading 1 is 99%, and that of reading 2 is 1%. (The
model adds the readings in which an allele was missed, or in which a
chromosome brings a haplotype that is not in the pool; here they are far
less probable than either.)

### What the model gives

Three numbers in the result come straight from these probabilities:

- **Chromosomes.** Each donor contributes two chromosomes. A donor who
  can be read in one way only gives them to the two haplotypes of that
  reading. The donor of the example gives 0.99 of a chromosome to each
  haplotype of reading 1, and 0.01 to each haplotype of reading 2. Added
  up over all donors, this is the number of chromosomes that carry a
  haplotype, which is why it is not always a whole number.
- **Donors.** For every haplotype, the number of donors whose most
  probable reading includes it.
- **Sure donors.** Those of them for whom that reading has a probability
  of 90% or more. These are the donors a haplotype really rests on. A
  haplotype with several of them is carried by people in whom it can be
  read off; a haplotype with none rests only on donors who can be read
  in more than one way.

The probabilities are probabilities about single donors. The model does
not give a trustworthy probability for a haplotype or a block as a
whole: one worked out from it was tried on simulated cohorts and claimed
more certainty than the truth bore out. The number of sure donors is
used in its place, and what it is worth was measured
([how far to trust it](#how-far-to-trust-it)).

### Where a stretch ends

Over a few neighbouring genes, the chromosomes of a cohort come in only
a few versions. Over a longer distance they come in more and more,
because chromosomes are reshuffled from one generation to the next, and
at some places much more often than at others. A stretch should end at
such a place.

The model decides this by comparing two accounts of the same donors. In
one, a run of genes has a single pool, and every chromosome is one
haplotype of it. In the other, the run is cut in two, each part has a
pool of its own, and a chromosome takes one haplotype from each. When
the genes are inherited together, the single pool makes the cohort more
probable: its list of haplotypes is hardly longer than the two separate
lists, and each chromosome names a haplotype once instead of twice. When
the two parts are inherited independently, the two pools do, because the
list of the single one would have to contain every combination. The
locus is cut wherever cutting makes the cohort more probable, by the
[likelihood](#the-model) above and nothing else, so there is no
threshold to set. (Counted in bits, the logarithm of the probability to
the base 2, this is the principle of the minimum description length.)

The pool of a run of genes is worked out gene by gene, and on the way a
reading of a donor that has become improbable, less than 1/10,000 of
the probability of the donor's best, is given up. What comes of a run
can differ a little with the end from which it is worked out. Every run
is therefore worked out from both of its ends, and the account under
which the cohort is more probable is the one that counts. Which end of
the locus the genes are listed from makes no difference to what is
found.

Nor do the names of the donors or the order of the rows of the table:
the donors are taken in the order of what they carry, not of their
names. Of two readings of a donor that are written as equally probable,
the one whose haplotypes come first is the most likely, the haplotypes
taken in the order of their alleles, gene by gene, with no allele before
the alleles and these in the order of their names.

A gene whose alleles combine freely with those of both its neighbours
becomes a stretch of its own.

### The order of the genes

The command has no map of any locus. It reads the order of the genes
from their names:

- The number after the hyphen of an immunoglobulin V gene counts the
  genes from the constant end of the locus (IGHV6-1 is the V gene next
  to the D genes), and a gene named after a neighbour lies beside it
  (IGHV3-30-3 beside IGHV3-30). D and J genes are taken by their
  number.
- The far V genes of the kappa locus (IGKV1D-39) mirror the near ones.
- Some genes lie elsewhere than their names say, most of them in
  stretches that only some chromosomes carry. They are placed where the
  gene order of IMGT has them:
    - between IGHV2-70 and IGHV1-69, from the far end: IGHV1-69D,
      IGHV1-69-2, IGHV2-70D. The copies do not lie beside the genes they
      are copies of.
    - between IGHV4-39 and IGHV3-38: IGHV1-38-4, IGHV3-38-3, IGHV3-43D,
      IGHV4-38-2.
    - IGHV5-10-1 and IGHV3-64D, which some chromosomes carry in place of
      IGHV3-9 and IGHV1-8, after these two and before IGHV3-7.
    - the far kappa genes IGKV1D-43 and IGKV1D-42 after IGKV1D-8, and
      IGKV6D-41 after IGKV1D-17.
- **The names of T cell receptor genes do not tell their order.** Their
  V genes are numbered by family, and the members of a family lie apart
  from each other (TRBV6-1, TRBV7-1, TRBV4-2 and TRBV6-2 follow each
  other on the chromosome). These genes are not put in any order: give
  it with `--gene-order`.

What the names give was held against the gene order of IMGT for the
three immunoglobulin loci of man, gene by gene (Lefranc and Lefranc,
*Biomolecules* 2022;12:381,
[doi:10.3390/biom12030381](https://doi.org/10.3390/biom12030381)), and
for the stretch between IGHV2-70 and IGHV1-69 and for IGHV5-10-1 and
IGHV3-64D against the reference genome GRCh38 as well.

Every locus is handled by itself. A gene whose name tells no place is
not joined with any other gene; the command says how many such genes
there are and names the first of them.

**The donors of a locus** are those in whom an allele of any of its genes
was found. A gene a donor shows nothing of is one the donor may lack, and
that can be said only where the locus was looked at. A table may hold two
plates, one of the heavy chain and one of the kappa chain, and a well may
have failed: such donors are left out of the haplotypes of that locus, the
command says how many they are, and `frequency` is a share of the
chromosomes of the donors that are left. (Of genes whose names tell no
place, those whose names begin with the same locus are taken together for
this.)
 On chromosomes that carry a
piece of the locus twice, or lack it, the true order differs from the
one the names give.

For a species whose gene names do not tell their place, or for a locus
you know better than its names do, give the order in a text file with
`--gene-order`: one gene per line, from one end of the locus to the
other. It does not matter which end the file begins with: the stretches,
the haplotypes, the blocks and all their numbers are the same. Only what
follows the list is turned around with it: the numbers of the stretches
(`stretch_id`), the places of the genes (`gene_at`), the order of the
rows, and which of two alleles is named first in the table of pairs.

```
IGHV4-B
IGHV3-A
IGHV1-C
IGHD2-X
```

The genes are then taken in the order of the file, and a gene the file
does not name is not joined with any other.

- An allele (`IGHV3-A*01`) stands for its gene. Empty lines and lines
  that begin with `#` are skipped.
- For several loci, or for names that do not begin with the locus, write
  a table with the headings `gene` and `locus` (tab or comma between
  them). The genes of one locus stay together, in the order of the file.

    ```
    gene    locus
    VH7     chr7
    VH2     chr7
    VK1     chr3
    ```

### Blocks

A haplotype names an allele for every gene of a stretch. Often only part
of it is firm: a few alleles that are always found together, while the
alleles of the other genes vary from one chromosome to the next. That
firm part is a block, and `--blocks-output` lists the blocks of every
stretch.

Blocks are built from a simple relation between two alleles. An allele
**comes with** another when both of these hold:

- at least 9 in 10 of the chromosomes that carry it carry the other as
  well (`a_with_b` of the [pairs](#two-alleles-at-a-time), as written,
  is at least 0.9), and
- at most 4 in 10 of the chromosomes without it carry the other.

The second condition is there because an allele that nearly every
chromosome has is found beside everything, which says nothing. A block
is then one allele together with every allele it comes with. Alleles
that all come with one another give the same block, which is listed
once. A block is listed when at least `--min-chromosomes` chromosomes
carry all its alleles.

Every limit of the command is held against the number as the table
writes it: a number of chromosomes to one decimal, a share and a
probability to three. A haplotype on 3.96 chromosomes is written as 4.0,
and with `--min-chromosomes 4` it is common.

Blocks can contain one another. In the example plate, three alleles of
neighbouring genes form a block on 60 chromosomes, and the same three
with an allele of a fourth gene form a block on 54 of them.

For every block the table gives two numbers:

- **`chromosomes`**: the chromosomes of the cohort that carry all its
  alleles.
- **`donors_sure`**: the donors in whom one chromosome is sure to carry
  all its alleles, with a probability of 90% or more. These are the
  donors the block really rests on.

**`support`** turns the second number into a word: `strong` from 5 sure
donors, `moderate` for 3 or 4, and `weak` for fewer. The limits come
from simulated cohorts, in which the true chromosomes are known:

| Support | Sure donors | Blocks that were real | Haplotypes that were real |
|---|---|---|---|
| strong | 5 or more | more than 99 in 100 | 99 in 100 |
| moderate | 3 or 4 | 16 of 17 | 30 of 31 |
| weak | fewer than 3 | 2 of 5 | 7 in 10 |

The same word is written for every haplotype and for every pair of
alleles.

### Two alleles at a time

`--pairs-output` answers the usual question directly. For every two
alleles of a stretch that are found on the same chromosome, it gives the
number of chromosomes that carry both, and what share that is of the
chromosomes that carry each of the two. In the example plate, the new
allele IGHV1-2\*02_S2215 is on 9 or 10 chromosomes, and every one of
them also carries IGHV1-3\*02.

A high share alone does not show that two alleles are inherited
together. A common allele is on most chromosomes, so it is found beside
almost anything. The table therefore also gives the number of
chromosomes that would carry both alleles if the two had nothing to do
with each other (`chromosomes_both_expected`). Two alleles are inherited
together when clearly more chromosomes carry both than this number. For
the pair above it is less than 1, against the 9 or 10 that are found.

The table also counts the donors in whom both alleles are found
(`donors_both`), and those of them in whom the two are sure to sit on
the same chromosome, with a probability of 90% or more, and not one on
each (`donors_sure`). A donor in whom one of the two was not found is
not among them, also when the model takes the allele to have been
missed: `donors_sure` is never more than `donors_both`. It says whether
each of the two comes with the other, by the rule the [blocks](#blocks)
are built from (`a_comes_with_b`, `b_comes_with_a`).

### Two alleles of one gene in the same donors

A chromosome is taken to carry one allele of a gene, so a donor has at
most two alleles of it, one on each chromosome. Two things break this
rule. A gene can be present twice on a chromosome, and its two copies
then travel together. Or a sequence can be reported as an allele without
being one: a copy of a real allele with an error, or a sequence from
another gene. Both show up in the same way, as two alleles of one gene
that keep being found in the same donors.

The command checks every gene for this and says so when it finds it:

```
Two alleles of one gene in the same donors more often than chance brings about: 1 pairs, the clearest IGHV1-30*01 and IGHV1-30*01_S1234 (30 of the 30 donors with the rarer one have both). Either the gene is there twice on a chromosome, or one of the two is no allele of it
```

`--same-gene-output` writes every two alleles of one gene that share a
donor, with the number of donors that would have both by chance, and
whether the two are found together more often than that
(`more_than_chance`). Chance is this: every chromosome has one allele of
the gene, and the chromosomes are paired at random, two to a donor. A
donor in whom one allele is found counts for two chromosomes with it. If
*A* chromosomes have the one allele and *B* the other, of *N* in all,
then *A* × *B* / (*N* − 1) donors are expected to have both, and the
probability of as many donors as there are, or more, is worked out
exactly.

Donors in whom no allele of the gene is found are left out. A gene that
failed in some wells says nothing of how its alleles go together:
counted in, a quarter of the wells without any allele would make two
ordinary alleles of the other donors look as if they kept together.

Around such a gene the haplotypes are less reliable: a sequence that is
not an allele gets haplotypes of its own, beside those of the allele it
was copied from. If one of the two is doubtful, [exclude](#table-exclude)
it and run the command again.

### DNA of cell lines

A B cell line has lost genes from one or both chromosomes, and the search
takes a lost gene for one that the chromosome never had. The haplotypes of
the V genes next to the join, of the D genes and of the J genes are then
not those of the people, and the search takes far longer. The command
warns before it starts when donors of the plate lack genes the way such
cells do ([DNA from cell lines](cell-lines.md)).

### How far to trust it

The command was tried on nine simulated cohorts of 96 donors and 40
genes, in which the true chromosomes are known:

- Of the blocks with strong support, 622 of 625 were real, of those with
  moderate support 16 of 17, and of those with weak support 2 of 5.
- Of the haplotypes with strong support, 245 of 247 were real, of those
  with moderate support 30 of 31, and of those with weak support 13 of
  18.
- Of the true haplotypes on three or more chromosomes, 77 in 100 were
  found (287 of 373). Where a donor can be read in several ways, its
  chromosomes are shared out between them, and a rare haplotype can then
  stay below `--min-chromosomes`.
- In all 21 cases, a stretch ended at a place where the simulated
  chromosomes are reshuffled most often.
- With the genes listed from the other end of the locus
  (`--gene-order`), every one of the nine cohorts gave the same
  stretches, haplotypes and blocks, with the same numbers.

The haplotypes of a donor come with a probability. In the same nine
cohorts, the two haplotypes of a donor were right about as often as
their probability says:

| `probability` | Donors, counted in every stretch | Said to be right | Right |
|---|---|---|---|
| 1.000 | 1083 | 1083 | 1075 |
| 0.99 to 1 | 692 | 689 | 674 |
| 0.9 to 0.99 | 516 | 496 | 456 |
| 0.7 to 0.9 | 264 | 215 | 193 |
| 0.5 to 0.7 | 193 | 114 | 111 |
| under 0.5 | 132 | 49 | 45 |

Of the sure donors, those from 0.9 on, 96 in 100 were right. The more
genes a stretch has, the more there is to tell haplotypes apart by. In
cohorts of 14 genes, half of the donors were sure (a third with 48
donors), and of the sure ones 92 in 100 were right with 48 or 96 donors
and 94 in 100 with 300. So the probabilities are a little too high, most
of all between 0.9 and 0.99.

What is missed matters. The simulated cohorts lack 3 in 100 alleles,
picked at random, and an allele on both chromosomes as often as one on a
single chromosome, though the model takes the first to be missed far
more rarely. With 3 in 100 this makes no clear difference: 92 in 100
sure donors were right, and 93 in 100 where such an allele was missed as
rarely as the model has it. With 1 in 10 (and `--missed 0.1`), it was 78
and 87 in 100. A well that lacks many alleles is therefore better
[left out](#table-exclude) than explained by a high `--missed`. Genes
that chromosomes lack are another matter, which the model knows of: with
four of the 14 genes missing from half of the chromosomes, 93 in 100
sure donors were right, and 94 in 100 in the same cohorts without that.

As a rule of thumb, a block or a haplotype with strong or moderate
support can be relied on, while one with weak support is a guess. A real
cohort differs from a simulated one, and these numbers will differ with
it.

The estimate rests on a few assumptions that are worth knowing:

- **Only whether an allele was found is used**, not how many reads it
  had. Whether a donor has an allele on both chromosomes, or on one with
  the gene missing from the other, cannot be seen in that donor. It is
  worked out from the cohort.
- **The donors are taken to be unrelated.** Relatives share whole
  chromosomes, which makes their haplotypes look more common than they
  are.
- **Each stretch is estimated by itself.** Nothing is said about which
  haplotype of one stretch sits on the same chromosome as which
  haplotype of the next.
- **A chromosome is taken to carry one allele of a gene.** Where a donor
  has three or more alleles of a gene, two of them are taken to be the
  two, and the command names the genes in which this happens.

| Option | Default | What it is for |
|---|---|---|
| `--donor-column` | donor | Column with the donor. |
| `--allele-column` | allele_name | Column with the allele name. The gene of an allele is its name up to the `*`. |
| `--gene-order` | from the names | File with the genes in their order along the chromosome, one per line. It may be a table whose first column, headed `gene`, holds the genes; a column `locus` then names the locus of each. |
| `--min-chromosomes` | 4 | A haplotype is common (`common`) when at least this many chromosomes carry it, as the table writes the number. |
| `--missed` | 0.03 | The chance that an allele a donor carries is not seen. With 0, an allele that is not seen is taken not to be there. |
| `--blocks-output` | none | File for the blocks: alleles of a stretch that are inherited together. |
| `--donors-output` | none | File for the two most likely haplotypes of every donor in every stretch. |
| `--pairs-output` | none | File for the alleles of a stretch that are found on the same chromosome, two at a time. |
| `--same-gene-output` | none | File for the alleles of one gene that are found in the same donor. |

**Output** table, one row per haplotype and gene. The common haplotypes
of a stretch are written, and those in the most likely pair of a donor.

| Column | What it holds |
|---|---|
| `locus` | The locus of the stretch. Empty for a gene whose place is not known. |
| `stretch_id` | The stretch, numbered from 1 along the loci. |
| `stretch_genes` | The number of genes of the stretch. A gene that goes with no neighbour is a stretch of one. |
| `stretch_accounted` | The share of the chromosomes that the common haplotypes of the stretch account for. |
| `stretch_settled` | `true` when four samples of what the donors carry, each begun elsewhere, came to agree. `false`: they still disagreed about a donor at the end, and the numbers of the stretch are approximate ([the model](#the-model)). |
| `haplotype_id` | The haplotype, numbered from 1 within its stretch, the one on most chromosomes first. |
| `chromosomes` | The chromosomes of the cohort that carry the haplotype. |
| `frequency` | Its share of the chromosomes of the donors [of the locus](#the-order-of-the-genes): `chromosomes`, divided by twice their number. |
| `donors` | Donors whose most likely two haplotypes include it. |
| `donors_sure` | Those of them whose two haplotypes are sure: a probability of 0.9 or more. |
| `support` | `strong` from 5 sure donors, `moderate` for 3 or 4, `weak` for fewer. |
| `common` | `true` when `chromosomes`, as written, is at least `--min-chromosomes`. |
| `gene` | A gene of the stretch. |
| `gene_at` | The place of the gene in its locus, counted from 1. |
| `allele` | The allele of that gene on the haplotype. Empty: no allele. |

**Output** `--blocks-output` file, one row per block and allele:

| Column | What it holds |
|---|---|
| `locus`, `stretch_id` | The stretch. |
| `block_id` | The block, numbered from 1 within its stretch, the one on most chromosomes first. |
| `block_alleles` | The number of alleles of the block. |
| `chromosomes` | The chromosomes of the cohort that carry all alleles of the block. |
| `donors_sure` | Donors in whom one chromosome is sure to carry all of them: a probability of 0.9 or more. |
| `support` | `strong` from 5 sure donors, `moderate` for 3 or 4, `weak` for fewer. |
| `gene`, `gene_at` | A gene of the block, and its place in its locus, counted from 1. |
| `allele` | The allele of that gene in the block. Empty: no allele. |

**Output** `--donors-output` file, one row per donor and stretch:

| Column | What it holds |
|---|---|
| `donor` | The donor. |
| `stretch_id` | The stretch. |
| `haplotype_a`, `haplotype_b` | The most likely two haplotypes of the donor, by their `haplotype_id`. The same number twice: the haplotype on both chromosomes. Of two pairs whose `probability` is written the same, the one whose haplotypes come first by their alleles ([where a stretch ends](#where-a-stretch-ends)). |
| `probability` | How likely these two are, among all pairs the donor fits. |
| `alleles_missed` | Alleles of the two haplotypes that were not found in the donor. |
| `alleles_left_out` | Alleles found in the donor that are on neither haplotype (a third allele of a gene). |

**Output** `--pairs-output` file, one row for every two alleles of a
stretch that at least one chromosome carries together. An empty allele
stands for no allele of the gene.

| Column | What it holds |
|---|---|
| `locus`, `stretch_id` | The stretch. |
| `gene_a`, `allele_a` | The first of the two, the one that comes first along the locus. |
| `gene_b`, `allele_b` | The second. |
| `chromosomes_a`, `chromosomes_b` | The chromosomes that carry the first, and the second. |
| `chromosomes_both` | The chromosomes that carry both. |
| `chromosomes_both_expected` | The chromosomes that would carry both if the two had nothing to do with each other. |
| `a_with_b` | The share of the chromosomes with the first that carry the second as well. |
| `b_with_a` | The share of the chromosomes with the second that carry the first as well. |
| `donors_both` | Donors in whom both alleles are found. Empty where one of the two is no allele. |
| `donors_sure` | Those of them in whom the two are sure to sit on one chromosome: a probability of 0.9 or more. Where one of the two is no allele, the donors in whom that is sure. |
| `a_comes_with_b` | `true` when the first comes with the second: at least 9 in 10 chromosomes with the first carry the second, at most 4 in 10 of those without it do, and at least `--min-chromosomes` carry both. |
| `b_comes_with_a` | The same for the second and the first. |
| `support` | `strong` from 5 sure donors, `moderate` for 3 or 4, `weak` for fewer. |

**Output** `--same-gene-output` file, one row for every two alleles of
one gene that are found in the same donor:

| Column | What it holds |
|---|---|
| `gene` | The gene. |
| `allele_a`, `allele_b` | The two alleles. |
| `donors_a`, `donors_b` | Donors in whom the first is found, and the second. |
| `donors_both` | Donors in whom both are found. |
| `donors_both_expected` | Donors who would have both if every chromosome had one allele of the gene and the chromosomes were paired at random. Donors without any allele of the gene are left out. |
| `p_value` | The probability of this many donors with both, or more, by chance. |
| `q_value` | The same, made stricter for the number of pairs compared (Benjamini-Hochberg). |
| `more_than_chance` | `true` when `q_value` is at most 0.05. |

---

## table

Small tools for tables, so that results can be combined without a
spreadsheet. All read tab-separated tables, gzipped or not
([Tables](inputs.md#tables) says what a table is), and write a gzipped
table (`.gz` is added to the output name), except `table to-fasta`.

No command writes over a table it reads. The file that would be written
counts, not the name as it was typed: `table sort t.tsv.gz t.tsv` is
refused, because `t.tsv` names the result `t.tsv.gz`.

No command rewrites a cell. Every cell is written as it stands in the
table that was read: a donor `007` stays `007`, a batch `1.50` stays
`1.50`. Two cells are the same when their text is the same, so `7` and
`7.0` are two values for `table unique`, for `table count` and as keys
of a join. Numbers are read only where a command asks for them: `table
sort` puts a column of numbers in the order of its numbers, and `table
filter` compares numbers with `--operator`.

The rows of a result stand in the order of the table that was read,
whatever its size: `table unique` and `table count` write the first row
of every combination in the order in which the combinations first
stand in the table, `table sort` keeps rows that are equal in its
columns in their order, and a join keeps the order of the left table.
A message about a row names the file and the line it stands in,
counting every line of the file.

A pattern (`--pattern` and the other options that take a regular
expression) is looked for in the text of a cell. On some texts a
pattern takes the engine more steps than it allows, as a repeat inside
a repeat does (`(a+)+`); whether the pattern is found there is then not
known, and the command stops with the pattern, the text and its place
instead of keeping or dropping the row on a guess. Write such a pattern
another way.

| Command | What it does |
|---|---|
| `table select` | Keep some of the columns. |
| `table filter` | Keep the rows in which a column holds a pattern, or a number on one side of a threshold. |
| `table sort` | Sort the rows. |
| `table unique` | Write every distinct combination of some columns once. |
| `table count` | Count the rows of every group. |
| `table transform` | Rewrite the text of a column. |
| `table left-join`, `table outer-join` | Join two tables on key columns. |
| `table collect` | Put many tables with the same columns one under the other. |
| `table to-fasta` | Write the sequences of a table as a FASTA file. |
| `table exclude` | Take the rows of some donors, alleles or sequences out of a table, and keep them in a second table. |

### table select, table unique, table sort

```
immunediscover table select novel.tsv.gz short.tsv -c donor,allele_name,count
immunediscover table unique novel.tsv.gz alleles.tsv -c allele_name
immunediscover table sort novel.tsv.gz sorted.tsv -c allele_name,donor
```

| Option | What it is for |
|---|---|
| `-c`, `--columns` | The columns, comma-separated. For `sort` the first counts most. |
| `-d`, `--descending` | `sort` only: largest first. |

`table unique` writes the columns named, with every distinct
combination of their cells once, in the order in which the combinations
first stand in the table.

`table sort` puts a column in which every filled cell is a number in the
order of its numbers (2 before 10), and any other column in the order
of its text (`D10` before `D2`). Rows with an empty cell come last, or
first with `--descending`. Rows that are equal in the columns named stay
in the order of the table.

A cell is a number for `table sort` when `table filter` can compare it
with one: `7`, `07`, `+7`, `7.0` and `7e0` are all seven. One cell that
is no number makes the column a column of text for `table sort`, and
stops `table filter --operator`.

### table filter

```
# only sequences not in the database
immunediscover table filter novel.tsv.gz new.tsv -c db_distance --operator ">" --threshold 0

# the alleles of one gene
immunediscover table filter novel.tsv.gz gene.tsv -c allele_name --pattern "^IGHV1-69\*"

# calls with at least one copy
immunediscover table filter novel.tsv.gz strong.tsv -c copies --operator ">=" --threshold 0.8
```

A sequence that is not in the database has `db_distance` above 0 (but
for one that fills in an `N` of its nearest allele, see
[Identity](columns.md#identity)). Its name does not tell: names with `_S` and digits also stand in databases
(394 of the 561 names of the KIARVA IGHV alleles have them), so a
pattern like `_S` keeps known alleles as well.

A pattern is looked for in the cell as it stands in the table, and an
empty cell is the empty text: `--pattern "^$"` keeps the rows without a
value, `--pattern .` those with one. With `--operator`, a row whose cell
is empty is never kept, and a cell that is no number stops the command
with its line.

| Option | What it is for |
|---|---|
| `-c`, `--column` | The column to look at. |
| `-p`, `--pattern` | For text: keep the rows in which the column holds this pattern (regular expression). |
| `--operator` | For numbers: `<`, `<=`, `>=` or `>`, in quotes. Needs `--threshold`. |
| `--threshold` | For numbers: the value the column is compared with. |

### table count

```
# in how many donors was each sequence found?
immunediscover table count new.tsv.gz per_allele.tsv -g allele_name --keep-columns gene --count-column n_donors
```

| Option | Default | What it is for |
|---|---|---|
| `-g`, `--group-by` | | Columns that define a group, comma-separated. |
| `--keep-columns` | all others | Other columns to keep; the value of the first row of the group is taken. |
| `--count-column` | count | Name of the column with the number of rows. It must not be the name of a column that is kept. A table of this program has a column `count` (reads) already: give the new column another name, as above, or the command stops rather than put the number of rows where the number of reads was. |

The groups stand in the order in which they first stand in the table,
however large the table is.

### table transform

```
# Donor_12 becomes D12
immunediscover table transform exact.tsv.gz renamed.tsv -c donor -p "^Donor_" -r D
```

Every place of a cell where the pattern is found is rewritten, from
left to right, and what stands between them stays: `-p _ -r -` turns
`Donor_1_a` into `Donor-1-a`. Tie the pattern to the start (`^`) or the
end (`$`) of the cell to rewrite one place, as above. An empty cell is
the empty text, and a cell that is left without a character is empty.

| Option | What it is for |
|---|---|
| `-c`, `--column` | The column to rewrite. |
| `-p`, `--pattern` | What to look for (regular expression). Parts in brackets can be used in the replacement. |
| `-r`, `--replacement` | What to put in the place of every match; `\1`, `\2` stand for the bracketed parts of that match. |
| `--new-column` | Also put the bracketed parts of every match, one after the other, into a new column of this name. The table must not have a column of this name yet. |

### table left-join, table outer-join

`left-join` keeps all rows of the first table, `outer-join` all rows of
both. The rows of the first table stay in their order; the rows that only
the second table has follow them.

```
immunediscover table left-join novel.tsv.gz donors.tsv joined.tsv -k donor
```

| Option | What it is for |
|---|---|
| `-k`, `--keys` | Columns that must be equal for two rows to be joined, comma-separated. |
| `--left-keys`, `--right-keys` | The key columns of each table, when they are named differently. |
| `--left-prefix`, `--right-prefix` | Text put in front of the names of the other columns of each table, with an underscore between: `--left-prefix l` turns `count` into `l_count`. |
| `--left-select`, `--right-select` | Columns to take from each table (default: all). The key columns are always taken. |

Two rows are joined when the text of their key cells is the same: `7`
and `07`, or `7` and `7.0`, are two keys. A table with an empty key cell
is refused, with the file and the line of the row. The command says how
many rows of each table found no partner; their cells of the other
table are empty. When no row found one, it warns.

When both tables have a column of the same name that is no key, the
column of the second table gets `_1` added to its name (`count` of the
second table is `count_1` in the result), and the command says so.
`--left-prefix` and `--right-prefix` give the columns names of your
choice instead.

### table collect

```
# several plates into one table
immunediscover table collect "plates/*_novel.tsv.gz" all_novel.tsv
```

The pattern, in quotes, says which files to take; `*` stands for any
text. All files must have the same columns. The column `file` is added
and says where each row came from. The command stops when no file
matches.

The result is never one of the tables that are read:

- When the pattern also names the result of an earlier run (`table
  collect "*.tsv.gz" all.tsv` run twice in one folder), that file is
  left out and the command says so. The second run gives what the first
  gave; with nothing changed it says that the result is already there
  ([a result that is already there](#a-result-that-is-already-there)).
- When the pattern names the output and that file is not a table of
  this command, the command stops: it would be read and then written
  over.
- A table that has a column `file` already was collected before, and is
  refused with its name instead of being collected a second time.
- A file a run leaves beside its result is no table to collect and is
  left out: the record of a run (`.run.tsv`), the lock of a result that
  is being written (`.lock`) and a file of a run that has not ended well
  (`.part`).

Every cell is passed on as it stands in its file: a column that holds
numbers in one table and names in another (a plate `7` here, a plate
`P2` there) is put together without a cell being rewritten. The tables
are read and written piece by piece, so tables of reads can be
collected too.

### table to-fasta

```
# the sequences that are not in the database, found in at least two donors
immunediscover table to-fasta novel.tsv.gz novel.fasta --not-in IGHV.fasta --min-donors 2
```

Writes a FASTA file that can be used as a database: every sequence
stands in it once, and every name stands for one sequence. What the
table says of a sequence in several rows is put together by the
sequence, so the order of the rows decides nothing:

- **One record per sequence.** A sequence that has several names in the
  table is written once, under the name most of its rows have (of names
  with as many rows, the first in the order of the alphabet). The names
  that are not written are listed.
- **One sequence per name.** A name is the first word of what the name
  column holds. A name that stands for several sequences, in whichever
  rows, is written for none of them: each is named after it, with `_S` and digits that stand
  for the sequence (`IGHV1-18*01_S0050` and `IGHV1-18*01_S7421`). With
  `--not-in`, a name that the given file has for another sequence is
  replaced in the same way. A warning lists every name that was changed.
- **Only sequences that were read.** A row without a sequence, or with
  a letter other than A, C, G and T in it, is not written; the command
  says how many. Small letters are read as capitals. A row with a
  sequence and no name stops the command, with its line.
- **Donors are counted per sequence.** `--min-donors 2` writes the
  sequences found in two or more donors: the donors of all rows of the
  sequence, whatever its name in a row and however many wells a donor
  has.

- **A sequence that is no allele is named.** With `--not-in`, and a table
  with the column [`segregates`](evidence.md#when-a-sequence-does-not-segregate),
  a warning names the new sequences for which most rows say `false`. They
  are written, as they may be what you are after, but nearly every donor
  has them, as a gene that the database lacks. Under the name of the
  nearest allele such a sequence makes the genotypes of that gene wrong in
  nearly every donor. Give it the name of its own gene in the FASTA file
  ([search genome](#search-genome) says where it lies), or leave it out
  with [`table exclude`](#table-exclude) `--alleles`.

`--not-in IGHV.fasta` is the way to get the sequences that the database
does not hold: sequences are compared, not names. A name says nothing
about being new (databases hold names with `_S` as well).

When no sequence is left (a plate on which nothing new was found), the
file is written without sequences, with a warning. It is an ordinary
result: [`fasta merge`](#fasta), the next step, adds nothing from it,
and the other commands that compare sequences take it as a [FASTA file
without sequences](inputs.md#fasta-files). Every sequence is written on
one line; a name that ends in `.gz` gives a compressed file.

| Option | Default | What it is for |
|---|---|---|
| `-n`, `--name-column` | allele_name | Column with the names. |
| `-s`, `--sequence-column` | sequence | Column with the sequences; several, comma-separated, are joined in the order given. |
| `--description-column` | none | Column whose text is written after the name. Of several descriptions of one sequence, the one most of its rows have. |
| `--not-in` | none | A FASTA file: write only the sequences that are not in it. |
| `--name-pattern` | none | Use only the rows whose name matches this pattern (regular expression). |
| `--strip-pattern` | none | Remove what matches this pattern from the names. |
| `--description-pattern` | none | Use only the rows whose description holds this pattern. With brackets in the pattern, the part the first pair encloses is written after the name; without, the whole description. Needs `--description-column`. |
| `--min-donors` | 1 | Write only sequences found in at least this many donors. |
| `--donor-column` | donor | Column with the donor, read only with `--min-donors`. It is read as text: the donors `7` and `07` are two donors. |
| `--no-sort` | off | Keep the order in which the sequences first stand in the table, instead of sorting by name. |

### table exclude

Takes rows out of a table: the rows of donors you name, of alleles you
name, or of sequences that are in a FASTA file. The rows that stay are
written to the output, and the rows that were taken out to a second
table when you name one with `--excluded`.

```
immunediscover table exclude alleles.tsv.gz included.tsv \
    --excluded excluded.tsv --donors D12 D40 --alleles 'IGHV1-69*01_S1234'
```

```
Donor D12: 14 rows excluded
Donor D40: 11 rows excluded
Allele IGHV1-69*01_S1234: 9 rows excluded
33 of 1,295 rows excluded, 1,262 kept: included.tsv.gz
The excluded rows: excluded.tsv.gz
```

Use it for a well that did not amplify, for donors of another experiment
on the same plate, or for a sequence you have found to be a chimera, a
wrong assignment or a gene of another locus. Give the table of one step,
and give the output to the next step in its place.

- **`--donors`** takes every row with one of the names in the column
  `donor`.
- **`--alleles`** takes every row with one of the names in the column
  `allele_name`, in whatever donor.
- **`--fasta`** takes every row whose sequence is in the FASTA file: the
  sequence is one of the file's sequences, is part of one, or holds one.
  Capital and small letters are the same base, and the names decide
  nothing. For every sequence that is taken out, a message says which
  sequence of the file it matched and whether the two names agree; a
  row that stays although the file has its name, with another sequence,
  is named as well. A row without a sequence is none of the file and
  stays; the command says how many there were. A [FASTA file without
  sequences](inputs.md#fasta-files) takes nothing out.

```
immunediscover table exclude novel.tsv.gz remaining.tsv --fasta known.fasta
```

Several of the three can be given together; a row goes when any of them
names it. A name that is not in the table is said so and is no error.

The table that is read is not changed, and every cell of the two tables
is written as it was read. A donor or an allele therefore comes back by
running the command again without its name. A table of reads, as
`preprocess demultiplex` writes it, can be given as well: it is read
piece by piece and the two tables are written like it.

| Option | Default | What it is for |
|---|---|---|
| `--donors` | none | Donors to exclude, one after the other. |
| `--alleles` | none | Alleles to exclude, one after the other. |
| `--fasta` | none | A FASTA file with the sequences to exclude. |
| `--excluded` | not written | Where to write the rows that were taken out (`.gz` is added). |
| `-n`, `--name-column` | allele_name | Column with the names. |
| `-s`, `--sequence-column` | sequence | Column with the sequences, read with `--fasta`; several, comma-separated, are joined in the order given. |

---

## fasta

| Command | What it does |
|---|---|
| `fasta merge` | Joins FASTA files into one that can be used as a database: every distinct sequence once, every name for one sequence. |
| `fasta diff` | Compares FASTA files by sequence and prints, for every two of them, what they share and what is in one only. |
| `fasta add-hash` | Prints a FASTA file with `_S` and digits that stand for the sequence added to every name. |
| `fasta regions` | Writes where the framework and CDR regions of V alleles lie. |

```
immunediscover fasta merge IGHV.fasta novel.fasta IGHV_plus.fasta
immunediscover fasta diff IGHV_old.fasta IGHV_new.fasta
immunediscover fasta add-hash alleles.fasta > named.fasta
immunediscover fasta regions IGHV.fasta regions.tsv
```

Every record a `fasta` command reads is checked: it has a name and a
sequence, and the sequence is written in A, C, G, T and N
([FASTA files](inputs.md#fasta-files)). A record that breaks this stops
the command, with its number and what is wrong. A file without any
record is a FASTA file without sequences: there is nothing in it to
merge, to compare or to name.

`fasta merge` takes the files to merge first and the result last, as
every command does; every file must exist. The result is written over a
file that is there only when that file is an earlier result of `fasta
merge`, as the record beside it says
([a result that is already there](#a-result-that-is-already-there)).
Any other file named last (the database, a file of new alleles) is
taken for a file to merge that was put in the place of the result, and
the command stops and shows the order of the arguments.

`fasta merge` compares the records by their sequences and by their
names. The name of a record is the name of its allele
([Allele database](inputs.md#allele-database-fasta)): the first word of
its line, or, in a line of IMGT/GENE-DB, the field `GENE*ALLELE`. What
follows the name is written after it and decides nothing; a line of
IMGT/GENE-DB is written whole after the name. Small and capital letters
of a sequence are the same.

- **The same sequence in several records** is written once, under the
  name of its first record. The other names are listed at the end.
- **The same name for different sequences** stops the command, with the
  name and the files: a name must stand for one sequence, because
  results are reported by name. This holds for every name in the files,
  also for one that is not written because its sequence goes by the name
  of an earlier record. Rename one of the records; or give
  `--prefer-last` to keep, of the records of one name, only the last
  (the others are named in a warning); or give `--add-source-prefix`
  to keep them all under names that start with the name of their file.
- **A file without sequences** adds nothing. When no file holds a
  sequence, the result is a FASTA file without sequences, with a
  warning.

Every sequence of the result stands on one line. A result whose name
ends in `.gz` is compressed.

| Option | What it is for |
|---|---|
| `--prefer-last` | The last record counts instead of the first: a sequence under several names takes the name of its last record, and of several sequences under one name only the last is kept. A later file counts more than an earlier one. |
| `--strip-pattern` | Remove what matches this pattern from the lines with the names. |
| `--add-source-prefix` | Put the name of the file, without its ending (and without `.gz`), and an underscore in front of each name: `a_IGHV1-2*02` for a record of `a.fasta` or of `a.fasta.gz`. Two files that would give the same prefix (`plate1/novel.fasta` and `plate2/novel.fasta`) are refused, as their names could not be told apart. |
| `--no-sort` | Keep the order in which the sequences first stand in the files, instead of sorting by name. |

`fasta diff` compares every two of the files it is given by their
sequences; the names are shown and decide nothing. A sequence that one
file holds under several names is compared under the first of them, and
the command says so.

```
$ immunediscover fasta diff a.fasta b.fasta
Comparing a.fasta and b.fasta by their sequences
  3 different sequences in the two files together
  1 sequence in both files
  1 sequence only in a.fasta:
    x2
  1 sequence only in b.fasta:
    x3
  1 sequence of both files has two names:
    x1 in a.fasta, y1 in b.fasta
```

`fasta add-hash` adds `_S` and four digits to the name of every record
(the first word of its line, or the field `GENE*ALLELE` of a line of
IMGT/GENE-DB); what follows the name stays after the new name, and the
sequence is printed on one line. The digits are derived from the
sequence, so the same sequence always gets the same suffix. Digits that a name already ends in are
replaced, and a record that already has the name of its sequence keeps
it. Two different sequences never get one name: where two sequences of
one name draw the same four digits, one of them gets six (or more), and
which one is decided by the sequences, not by their order in the file.

`fasta regions` writes a table with one row per allele of the file
(compressed when its name ends in `.gz`). The
regions are found in the allele itself, from its two conserved cysteines
and the tryptophan, with the boundaries of North, Lehmann and Dunbrack
(2011); [Regions](web-app.md#regions) says how. They are known for V
alleles of the heavy chain (`IGHV`).

| Column | What it holds |
|---|---|
| `allele_name` | The allele, as it is named in the FASTA file ([Allele database](inputs.md#allele-database-fasta)). |
| `chain` | The kind of chain (`IGH`). Empty for an allele of a kind whose regions are not known. |
| `regions_found_in` | The allele the regions were found in: the allele itself or, when one of its three residues is changed, another allele of its gene with as many bases. Empty when no regions were found. |
| `fr1_first`, `fr1_last` | The first and the last base of FR1, counted from the first base of the allele. |
| `cdr1_…`, `fr2_…`, `cdr2_…`, `fr3_…`, `cdr3_…` | The same for the other regions. CDR3 is what the V allele holds after the second cysteine. |

---

## serve

Opens [the web app](web-app.md) from the installed program, without the
internet:

```
immunediscover serve
```

The command prints the address of the page, `http://localhost:8765/`,
and hands the page out until it is stopped with Ctrl+C. The page is the
one the program was built with and has its version. The analyses run in
the browser; nothing is computed by the command, and no log is kept.

```
immunediscover serve --work-dir analyses
```

keeps the analyses in the folder `analyses` of the computer that serves
the page, a folder per analysis, where every browser that opens the page
finds them and from where their files can be copied
([A folder for the analyses](web-app.md#a-folder-for-the-analyses)).

| Option | Default | What it is for |
|---|---|---|
| `--port` | 8765 | The port the page is served on. A browser keeps the analyses of every port apart, so the same port shows the same kept analyses. When the port is taken the command stops and says so. |
| `--host` | 127.0.0.1 | The name or address of this computer that the page is served on. With the default only this computer can open the page. [From another computer](web-app.md#from-another-computer) the page works on one thread and keeps no analyses; a tunnel avoids both. |
| `--work-dir` | none | Keep the analyses in this folder of the computer that serves the page, instead of in the storage of each browser. The folder is made when it is not there. A file may be 500 MB at most; larger ones are not sent to the folder. Everyone who can open the page can open, change and delete the analyses in it. |

---

## completions

Prints a script that lets the shell complete commands, options and the
values of options with the Tab key:

```
immunediscover completions bash
```

`bash` and `zsh` are supported. How to switch it on for good is described
under [installing](install.md#completing-commands-with-the-tab-key).
