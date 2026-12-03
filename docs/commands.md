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
[analyze cooccurrence](#analyze-cooccurrence) · [table](#table) ·
[fasta](#fasta) · [completions](#completions)

## Options of every command

| Option | Default | What it is for |
|---|---|---|
| `--log <FILE>` | `immunediscover.log` in the folder the command is run from | Where the log of the run is kept. |
| `--no-log` | off | Keep no log of this run. |
| `--no-plot` | off | Do not show the charts on the screen. Their numbers still go to the log. |
| `--color <WHEN>` | auto | `auto`, `always` or `never`. With `auto`, warnings, errors, charts and the help are coloured on a terminal and plain in a file or a pipe. Setting the variable `NO_COLOR` also switches colour off. |
| `-h`, `--help` | | The options of the command with an example. `-h` is the short form. |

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
2026-11-30 21:45:02 [4711]   version 0.7.0, in /data/plate1
2026-11-30 21:45:09 [4711]   Loaded 96,000 reads
2026-11-30 21:45:31 [4711] ! plate1.tsv: 2 rows have not as many fields as the first line
2026-11-30 21:46:40 [4711] = finished in 1 min 38 s
```

| Mark | The line is |
|---|---|
| `$` | the command, written so that it can be pasted into a shell |
| (none) | a message of the run |
| `!` | a warning |
| `E` | the error a run stopped on |
| `=` | the end: `finished in ...` or `failed after ...` |

Each line starts with the time and the number of the process, so runs
working in the same folder at the same time can be told apart. A command
without an end line was interrupted. Asking for help, or a command line
that is refused, is not a run and is not logged.

```
# all commands that were run in this folder
grep '] \$ ' immunediscover.log

# everything one run said
grep '\[4711\]' immunediscover.log
```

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
covers the whole fragment. The procedure and its defaults are those of
`usearch -fastq_mergepairs`. [Merging read pairs](merge-pairs.md) explains
the steps, the report and the settings.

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
| `--min-overlap` | 16 | Smallest number of bases the two reads must share. |
| `--max-differences` | 5 | Largest number of bases on which the two reads may differ in the overlap. Raise it for long overlaps. |
| `-i`, `--min-identity` | 0.9 | Smallest share of the overlap on which the two reads must agree. Both this and `--max-differences` must hold. |
| `--discard-staggered` | off | Leave out pairs in which a read runs past the start of the other (fragments shorter than a read). Without it such pairs are merged and the ends that stick out are left out. |
| `--min-merged-length` | none | Leave out merged reads shorter than this. |
| `--max-merged-length` | none | Leave out merged reads longer than this. |
| `--min-quality` | none | Leave out merged reads that hold a base below this quality. |
| `--max-quality` | 42 | Highest quality written for a merged base. |
| `--expected-errors-in-name` | off | Add the [expected number of errors](merge-pairs.md#expected-errors-of-a-read) of each merged read to its name, as usearch does (`read7;ee=0.12;`). Needed to keep the number when the output is FASTA. |

At the end two [charts](#charts) are shown: what became of the pairs, and
the lengths of the merged reads. Pairs that could not be merged are
counted by reason and not written.

---

## preprocess demultiplex

Sorts the reads of a plate into donors by the index sequences at the two
ends of every read. The reads are one read per fragment, as FASTQ or
FASTA: the file of a single-end run, or the merged reads of a paired-end
run.

```
immunediscover preprocess demultiplex plate.fastq.gz indices.tsv demux.tsv
```

A read is given to the donor of the first row of the sheet whose forward
index stands at its start and whose reverse index stands at its end. The
command says how many reads it gave to a donor and what became of the
others:

```
Reads: 1,101,377; given to a donor: 1,041,902 (94.6 %)
  - 21,440 (1.9 %) carry a pair of indices but are shorter than 200 bases (--min-length) and are left out
  - 38,035 (3.5 %) carry no pair of indices of the sheet; they are written to demux.tsv.unassigned.fastq.gz
```

With `--max-expected-errors` a further line counts the reads left out for
their qualities.

Two warnings point to a cause when many reads carry no pair of indices:

- Reads that carry their indices **when read in the other direction**
  (checked on the first 5,000 such reads). If nearly all reads lie this
  way, the two files were probably given to `preprocess merge-pairs` in
  the wrong order, or the sheet describes the reads from their other
  end. If about half do, the library holds fragments in both directions,
  and that half is not used.
- More than half of the reads without a pair of indices, and not turned
  around: check the index sequences in the sheet.

At the end the reads per donor are shown as a [chart](#charts); donors
with very few reads are marked.

| Option | Default | What it is for |
|---|---|---|
| `-l`, `--min-length` | 200 | Reads shorter than this are dropped. Set it a little below your amplicon length. |
| `-s`, `--split` | off | Also write one file of reads per donor (FASTQ, or FASTA when the reads have no qualities). |
| `--no-unassigned` | off | Do not write the reads without a pair of indices to a file; they are still counted. |
| `--max-expected-errors` | none | Leave out reads with more [expected errors](merge-pairs.md#expected-errors-of-a-read) than this (column `expected_errors`). With 1, the reads that are kept most likely hold no error. Without the option no read is left out for its qualities. Needs FASTQ reads, or FASTA reads with `ee=` in their names. |
| `--forward-array-index [SEQUENCE]` | off | For libraries with an array index: a further index that every read carries before the forward index of its well. Such a read starts with 2 bases, then the array index, then 24 bases, then the forward index of the sheet. Without the option no array index is expected. With `auto`, or the option alone, a sample of the reads is looked at to find out whether they have an array index and which is the most common one; that one is used, or none if the reads start with the forward index. With a DNA sequence, only reads with that array index are assigned. |
| `--case-pattern` | none | Keep only donors whose identifier matches this pattern. |

**Output** `demux.tsv.gz`: one row per read. The table is written while
the reads are split, so the command needs little memory whatever the
size of the plate.

| Column | Meaning |
|---|---|
| `well`, `case` | Where the read belongs. |
| `name` | Name of the read. |
| `genomic_sequence` | The sequence of the read, whole: with its indices and, for a library with an array index, with what stands before them. |
| `expected_errors` | The [expected number of errors](merge-pairs.md#expected-errors-of-a-read) of the read, from its qualities (FASTQ) or from `ee=` in its name (FASTA). Empty when neither is there. `search exact` and `discover alleles` carry it into their tables, as the mean and median over the reads of every row; nothing is decided by it. |

**Output** `demux.tsv.gz.gzi`: an index of the table, for programs that
show or read a part of it without unpacking all of it (the [web
app](web-app.md#files-and-downloads) does). The table is gzip written in
blocks, the format of `bgzip`: everything that reads a gzipped table
reads it, and the index can be deleted without harm. The commands of
this program do not need it.

**Output** `demux.tsv.log`: one row per well that was given reads. Check
it for empty or weak wells, and for which pair of indices a well was
told by.

| Column | Meaning |
|---|---|
| `well` | The row of the index sheet, from 1. |
| `case` | The donor of that row. |
| `forward_index`, `reverse_index` | The two indices of that row, as the sheet has them: the reads of the well start with the one and end with the other. |
| `count` | Reads given to the well. |
| `mean_length`, `std_length` | Mean and standard deviation of their lengths. |

**Output** `demux.tsv.array-indices.tsv`, written when the array index
was found out from the reads (`--forward-array-index auto`): every array
index seen in the sample (`array_index`; `none` for reads that start
with the forward index of a well), its `reads`, its `share` of the reads
that fit the sheet, and which one was `used`.

**Output** `demux.tsv.unassigned.fastq.gz`: the reads that carry no pair
of indices of the sheet, as they were read (`.unassigned.fasta.gz` when
the reads have no qualities). Written only when there are such reads; a
file of an earlier run with the same output name is removed. Look into it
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

### Options

| Option | Default | What it is for |
|---|---|---|
| `-g`, `--gene` | V | Gene type: `V`, `D` or `J`. Decides on which side of the allele the recombination signal is expected. |
| `-c`, `--min-count` | 5 | Minimum reads of an allele in a donor (`count`: all reads that contain the allele, whatever is next to it). |
| `-r`, `--min-ratio` | 0.1 | Minimum reads relative to the best allele of the same gene in the donor (`ratio`). Removes weak second alleles that are errors. |
| `--min-full-count` | as `--min-count` | Minimum reads that show the allele with the same bases next to it (`full_count`). It cannot be larger than `--min-count`, of which these reads are a part. |
| `--min-full-ratio` | as `--min-ratio` | Minimum of those reads relative to the best of the same gene in the donor (`full_ratio`). |
| `--min-allele-median-ratio` | 0.05 | Minimum for the allele's reads relative to what this allele usually has across donors. Removes alleles present in a trace amount compared with other donors (cross-contamination). |
| `--min-gene-median-ratio` | 0.05 | The same for the whole gene. |
| `--rss` | heptamer | Which parts of the recombination signal to report next to the allele: any of `heptamer`, `spacer`, `nonamer`, comma-separated. |
| `--rss-side-bases` | none | Report a fixed number of bases on the signal side instead of the signal parts. |
| `--far-side-bases` | 13 | Bases to report on the other side of the allele. |
| `--flank-variants` | 1 | How many versions of the neighbouring bases to report per allele. |
| `--read-border` | 0 | Bases at each end of the read that the reported neighbourhood must not reach into; reads where it does are rejected. |
| `--adjust-rss-side` | off | Shorten `--rss-side-bases` per gene automatically so that the bases stay clear of `--read-border`. |
| `--adjust-share` | 1 | With the option above: share of a gene's reads that must be clear of the border. |
| `--reference-genes` | none | Reference genes; adds columns with counts relative to them (see below). |
| `--allele-thresholds` | none | Table of allele names with a minimum `allele_share_of_gene` for each ([format](inputs.md)). |
| `--gene-thresholds` | none | Table of gene names with a `gene_share_of_case` limit for each. |
| `--gene-prefix` | IG | Only genes whose name starts with this text are analysed; others (control genes) are left out. |
| `--compare-fasta` | none | A second FASTA; adds the column `in_compared_fasta`, saying whether each sequence is in it. |
| `--write-unfiltered` | off | Also write every match before the thresholds, to `<output>.unfiltered.tsv.gz`, for troubleshooting. |
| `--max-reads` | 0 | Use only the first N reads (0 = all). For quick tests. |

### Output

One row per allele found in a donor (and, with `--flank-variants` above
1, per version of the neighbouring bases).

The table is built like every table of sequences; the shared columns are
defined once, in [Columns of the result tables](columns.md):

| Columns | What they are |
|---|---|
| `well`, `case`, `gene`, `allele_name`, `sequence` | [Identity](columns.md#identity). Every row is an allele of the database, so `allele_name` is its name there. |
| `count`, `ratio`, `full_count`, `full_ratio`, `flank_index` | [Counts](columns.md#counts). |
| the neighbouring bases | This command's own columns, see below. |
| `gene_count`, `case_count`, `allele_share_of_gene`, … | [The plate](columns.md#the-plate). The filters `--min-allele-median-ratio`, `--min-gene-median-ratio`, `--allele-thresholds` and `--gene-thresholds` act on these. |
| `copies`, `donors_seen`, `carriers`, `segregates` | [Evidence](columns.md#evidence), as far as it can be said without sequences outside the database. |
| `expected_errors_mean`, `expected_errors_median` | [Read quality](columns.md#read-quality). |

Neighbouring bases, depending on `-g` and `--rss`:

| Gene type | Columns |
|---|---|
| V | `prefix` (bases before the allele), then `heptamer`, `spacer`, `nonamer` after it |
| J | `nonamer`, `spacer`, `heptamer` before the allele, then `suffix` (bases after it) |
| D | `pre_nonamer`, `pre_spacer`, `pre_heptamer` before; `post_heptamer`, `post_spacer`, `post_nonamer` after |
| any, with `--rss-side-bases` | `prefix`, `suffix`, `prefix_len`, `suffix_len` |

Optional columns: `in_compared_fasta` (with `--compare-fasta`: `true` if
the sequence is in that file); `count_<gene>_ratio`, `ref_gene_count`,
`ref_gene_count_<gene>_ratio` (with `--reference-genes`): counts relative
to the reference gene.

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
(`--ignore-end`); in every read that holds it, the end is rebuilt from the
read up to the heptamer.

| Option | Default | What it is for |
|---|---|---|
| `--chain` | IGHV | `IGHV`, `IGKV` or `IGLV`: which heptamer list to use. |
| `-j`, `--heptamers` | heptamers.json | File with the accepted heptamers ([format](inputs.md)). |
| `--max-heptamer-distance` | 1 | Differences allowed between a heptamer in the read and the listed ones. |
| `--ignore-start` | 0 | Bases to ignore at the start of each database allele when searching. |
| `--ignore-end` | 8 | Bases to ignore at the end of each database allele; the end is then rebuilt from the read up to the heptamer. |
| `-c`, `--min-count` | 1 | Minimum reads of a sequence in a donor (`count`). |
| `-r`, `--min-ratio` | 0 | Minimum reads relative to the best sequence of the same gene in the donor (`ratio`), as in `search exact`. |
| `--min-ratio-within-allele` | 0.25 | Minimum reads relative to the best sequence rebuilt from the same database allele in the donor (`ratio_within_allele`). Removes rarely seen ends. |
| `--max-reads` | 0 (all) | Use only the first reads. For quick tests. |

**Output** `summary.tsv`, one row per donor, rebuilt sequence and
heptamer, built like every table of sequences
([Columns of the result tables](columns.md)):

| Columns | What they are |
|---|---|
| `well`, `case`, `gene`, `allele_name`, `nearest_allele`, `sequence`, `db_distance` | [Identity](columns.md#identity). `sequence` is the allele up to the heptamer; `nearest_allele` the database allele it was rebuilt from. |
| `count`, `ratio`, `full_count`, `full_ratio`, `flank_index` | [Counts](columns.md#counts). The heptamer takes the place of the neighbouring bases: `full_count` are the reads with this sequence and this heptamer. |
| `heptamer` | The heptamer found after the sequence. |
| `ratio_within_allele` | `count` relative to the best sequence rebuilt from the same database allele in the donor. |
| `gene_count`, `case_count`, `allele_share_of_gene`, … | [The plate](columns.md#the-plate). |
| `copies`, `donors_seen`, `carriers`, `segregates` | [Evidence](columns.md#evidence), as in `search exact`. |
| `expected_errors_mean`, `expected_errors_median` | [Read quality](columns.md#read-quality). |

**Output** `hept.tsv.gz`, one row per read with a match: `well`, `case`,
`nearest_allele`, `sequence` (the allele as found, up to the heptamer),
`full_match` and `trimmed_match` (positions of the whole and of the
shortened allele in the read), `db_length`, `full_length` (length up to
the heptamer), `heptamer`, and `expected_errors` of the read.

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
| `-c`, `--chromosome` | none | Keep only the candidates whose nearest place is on this chromosome: 14 for the heavy chain, 2 for kappa, 22 for lambda. Without it every candidate is kept. |
| `--region` | the regions with immunoglobulin genes | A stretch of the genome to look in instead, written as for a genome browser: `chr2:88500000-90500000` (record, first and last base counted from 1). May be given several times. Needs one of the named genomes or a `.2bit` file. |
| `-n`, `--name-column` | allele_name | Column with the names. |
| `-s`, `--sequence-column` | sequence | Column(s) with the sequence; several are joined in the order given. |
| `-i`, `--min-identity` | 0.8 | How near a place must be to a candidate to count. 0.8 allows one difference per five bases, enough to find the nearest relative of a gene that the genome does not hold. |
| `--header-pattern` | none | With `--chromosome`: count only records of the chromosome whose header matches this pattern, for example `Primary Assembly|alternate locus` to leave out the patches of an NCBI genome. |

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
| `genome_distance` | Differences between the candidate and the genome there: mismatches, bases only in the candidate, bases only in the genome. 0 means the genome holds the candidate unchanged. |
| `genome_cigar` | The alignment along the genome: `=` equal, `X` different, `I` base only in the candidate, `D` base only in the genome. |
| `genome_sequence` | The bases of the genome at that place, written in the orientation of the candidate. |
| `genome_other_chromosome`, `genome_other_position` | The nearest place on any other chromosome: the chromosome, and the record with the first base of the place. Empty if there is none within `--min-identity`. |
| `genome_other_distance` | Its differences. The larger it is beside `genome_distance`, the clearer the candidate belongs where it was placed. Equal numbers mean that the genome holds the sequence in both places; the log warns about such candidates. |

With `--chromosome`, the candidates that are not kept are written to a
second file, `located.tsv.discarded.tsv`, with the same columns: where
each of them lies instead.

**Which regions of the named genomes are read**

Every one of the three assemblies was read through once and every place
noted that resembles a V or J allele of the heavy chain; places near
each other were joined into regions. Those are the heavy-chain locus at
the end of chromosome 14, with the D genes between its V and J genes,
and the places elsewhere that hold relatives of its genes, mainly on
chromosomes 15 and 16. For GRCh38 they include the alternate haplotype
of the locus and the patches. Together they are two to four million
bases. A candidate of the heavy chain therefore finds its nearest place
in the whole genome, although only those regions are fetched.

Light-chain genes lie outside these regions. For them, name the stretch
with `--region`, or give the genome as a file or as the address of its
FASTA file, which is then read from start to end.

**Good to know**

- From a named genome, the search takes about ten seconds: some twenty
  small requests to the server and under a megabyte in all.
- A whole genome as FASTA is searched at about 60 million bases per
  second on two processor cores, which makes about a minute for a human
  genome. Read from the internet, it takes as long as the download of
  900 MB on your connection.
- Sequences shorter than 30 bases are only found where the genome holds
  them unchanged, and a sequence as short as a D gene occurs in many
  places by chance. Look for short genes together with the bases around
  them: `-s sequence_with_flanks` takes the column of `discover alleles` that holds the
  gene with its surroundings.
- A gene that the genome does not hold is matched to its nearest
  relative, with a larger `genome_distance`. For most immunoglobulin
  genes that relative is on the same chromosome.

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
| `--min-signal-log-odds` | 0 | The least log-odds of the signals in a read (column `signal_log_odds`). A read below it is left out: at 0, a read that fits the signals of a D gene no better than random bases. The four signal parts are weighed together, so a gene with an unusual base in one of them is kept. A large negative number, such as -1000, keeps every read. |
| `--min-gene-length`, `--max-gene-length` | 10, 70 | Shortest and longest D gene considered. |
| `--min-heptamer-prob-pre`, `--min-heptamer-prob-post` | 0 (off) | Minimum probability the model gives the heptamer before and after the gene (columns `heptamer_prob_pre`, `heptamer_prob_post`). Off unless given: one unusual base brings a heptamer below 0.05, so such a threshold removes D genes whose heptamer differs from that of the known genes. |
| `-c`, `--min-count` | 10 | Minimum reads for a found D to be reported. |
| `-r`, `--min-ratio` | 0.2 | Minimum ratio to the gene's best allele for a found D to be reported. |
| `--max-reads` | 0 | Use only the first N reads. |

**Output**, one row per D sequence per donor, built like every table of
sequences ([Columns of the result tables](columns.md)):

| Columns | What they are |
|---|---|
| `well`, `case`, `gene`, `allele_name`, `nearest_allele`, `sequence`, `db_distance` | [Identity](columns.md#identity). `sequence` is the D gene found. |
| `count`, `ratio` | [Counts](columns.md#counts). |
| `pre_nonamer`, `pre_spacer`, `pre_heptamer`, `post_heptamer`, `post_spacer`, `post_nonamer` | The recombination signals found on both sides. |
| `signal_log_odds` | Whether the signals of a D gene are there: how many times better the read fits the two heptamers and two nonamers of the model than bases drawn at random, as a power of ten (`--min-signal-log-odds`). See [below](#what-the-model-says-about-a-read). |
| `placement_doubt` | How unsure the model is about where the gene lies in the read, 0 to 1 (`--max-placement-doubt`). |
| `heptamer_prob_pre`, `heptamer_prob_post` | The probability the model gives the seven bases of the heptamer before and after the gene, 0 to 1: the product, over the seven positions, of how often the heptamers it learned from have that base there (`--min-heptamer-prob-pre`, `--min-heptamer-prob-post`). The usual heptamer scores highest; one unusual base lowers it several times. |
| `heptamer_logp_pre`, `heptamer_logp_post` | The natural logarithm of `heptamer_prob_pre` and `heptamer_prob_post`. |
| `log_path_prob`, `log_total_prob` | For diagnostics, natural logarithms: the probability the model gives the read with the gene at the place reported, and summed over every place tried. |
| `gene_count`, `case_count`, `allele_share_of_gene`, … | [The plate](columns.md#the-plate). |
| `copies`, `evidence`, `relation`, `donors_seen`, `carriers`, `segregates`, `usual_parent_ratio` | [Evidence](columns.md#evidence). |
| `expected_errors_mean`, `expected_errors_median` | [Read quality](columns.md#read-quality), over the reads in `count`. |

A row is one sequence in one donor, whatever stands around it. The
signals of a row are those most of its reads show (of versions with as
many reads, the one read first), so a misread base in a signal of one
read does not end up in the table; `signal_log_odds`, `placement_doubt`
and the probabilities are those of the first read with these signals.
`allele_name`, `nearest_allele` and `db_distance` come from `sequence`
alone.

#### What of the signals is used

A recombination signal is a nonamer, a spacer of twelve bases and a
heptamer. The model holds all three on both sides of the gene, and uses
them for two things:

- **Where the gene lies in a read** is decided by everything: the bases
  of nonamers, spacers and heptamers, and the length and bases of the
  gene. Of all places the row of parts could lie at, the best is
  reported.
- **Whether the read holds a D gene at all** (`signal_log_odds`) is
  decided by the two heptamers and the two nonamers alone, each pair
  twelve bases apart. The length of a spacer counts, its bases do not.

#### What the model says about a read

The model answers two questions about a read, and they are different
questions.

**Are the signals of a D gene there?** `signal_log_odds` holds the two
heptamers and the two nonamers of the model, twelve bases and a gene
apart, against bases drawn at random. It is a power of ten: 0 means the
read fits the signals as well as random bases do, 3 a thousand times
better, 12 a million million times better; below 0 it fits random bases
better. A base that the known genes never show at its place costs about
4. The spacers and the gene itself do not count: they differ from one D
gene to the next, the model knows them only from the known genes of the
plate, and a gene that is not among those would be held against them.
Reads below 0 are left out (`--min-signal-log-odds`); the command says
how many were kept. One base that the known genes never show costs about
4 of the 10 to 14 a D gene usually has, so a gene with an unusual
heptamer stays well above 0, while reads of other genes lie far below.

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
| `examples` | The number of training examples behind the model: known D alleles with their signals, as the donors show them. |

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
  `discover alleles` (columns `case`, `allele_name`, `sequence` and
  `count`; `well` is used when it is there).
- `judged.tsv`: where to write the table with the answers (`.gz` is
  added).

| Option | Default | What it is for |
|---|---|---|
| `--min-overlap` | 10 | Bases the two sequences must have in common where they are joined. Copying changes from one fragment to another only where the two are alike. |
| `--max-parent-ratio` | 0.25 | The most reads a chimera has beside the rarer of its two sequences, as a share. Up to this share the sequence can be a chimera, with twice the share or more it is none, between the two it is unclear. |
| `--min-probability` | 0.5 | The least probability of being a chimera that the bases of a sequence must give (question 4 below). A sequence below it that is a chimera by the other three questions is unclear. With 0 the bases are not asked. |

**How the answer is reached**

Four questions are asked of every sequence, in this order.

1. *Is it built like a chimera?* In a donor, the sequence must be
   identical to one sequence from its first base up to some base, and
   identical to another sequence from some base to its last, and the two
   stretches must share at least `--min-overlap` bases. Both of these
   sequences must have more reads in that donor than the sequence
   itself: a chimera is made from them. They may be alleles of the same
   gene or of different genes. A sequence with a base that neither of
   the two has at its place is not built like a chimera.
2. *Do all its donors have the two sequences?* A chimera is made in a
   well from what is there. If one donor has the sequence without two
   such sequences, the sequence exists on its own, and the answer is
   `no`.
3. *How many reads does it have beside them?* A chimera is a
   by-product. Its reads are divided by the reads of the rarer of the
   two sequences, in every donor that has both, and the median is
   taken. With twice `--max-parent-ratio` or more the answer is `no`,
   because that is as much as an allele has; between
   `--max-parent-ratio` and twice that it is `unclear`.
4. *Do its bases say chimera?* A sequence can be built like a chimera
   without being one. Take a sequence that differs from an allele at a
   single base. If another sequence of the donor has that base at that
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
   from the nearest of the two.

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
once.

CHMMera takes a database of alleles as its references. Here the
references are the sequences that have more reads than the sequence in
the same donor: those are what a chimera can have been made from in
that well. The probability is computed in every donor in which the
sequence is built like a chimera, and the median is reported. The
settings are those of CHMMera: a chimera has a probability of 0.02
before the bases are looked at, and the mutation rate starts at 0.05
per base.

The model was made for sequences of B cells, which carry mutations of
their own. The sequences here carry only errors of copying and reading,
which are rarer. The model therefore accepts a changed base more
readily than these data call for, and its probability for a sequence
one or two bases from an allele is low even when the sequence is a
chimera. That is why a low probability makes the answer `unclear` and
never `no`.

If you use the answers of this command, cite: Chernyshev M, Stålmarck
A, Corcoran M, Karlsson Hedestam GB, Murrell B. Detection of PCR
chimeras in adaptive immune receptor repertoire sequences.
*Bioinformatics* 2025;41(11):btaf576.
[doi:10.1093/bioinformatics/btaf576](https://doi.org/10.1093/bioinformatics/btaf576)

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
| `genome_distance` | Differences between the candidate and the genome there: mismatches, bases only in the candidate, bases only in the genome. 0 means the genome holds the candidate unchanged. |
| `genome_cigar` | The alignment along the genome: `=` equal, `X` different, `I` base only in the candidate, `D` base only in the genome. |
| `genome_sequence` | The bases of the genome at that place, written in the orientation of the candidate. |
| `genome_other_chromosome`, `genome_other_position` | The nearest place on any other chromosome: the chromosome, and the record with the first base of the place. Empty if there is none within `--min-identity`. |
| `genome_other_distance` | Its differences. The larger it is beside `genome_distance`, the clearer the candidate belongs where it was placed. Equal numbers mean that the genome holds the sequence in both places; the log warns about such candidates. |

With `--chromosome`, the candidates that are not kept are written to a
second file, `located.tsv.discarded.tsv`, with the same columns: where
each of them lies instead.

**Which regions of the named genomes are read**

Every one of the three assemblies was read through once and every place
noted that resembles a V or J allele of the heavy chain; places near
each other were joined into regions. Those are the heavy-chain locus at
the end of chromosome 14, with the D genes between its V and J genes,
and the places elsewhere that hold relatives of its genes, mainly on
chromosomes 15 and 16. For GRCh38 they include the alternate haplotype
of the locus and the patches. Together they are two to four million
bases. A candidate of the heavy chain therefore finds its nearest place
in the whole genome, although only those regions are fetched.

Light-chain genes lie outside these regions. For them, name the stretch
with `--region`, or give the genome as a file or as the address of its
FASTA file, which is then read from start to end.

**Good to know**

- From a named genome, the search takes about ten seconds: some twenty
  small requests to the server and under a megabyte in all.
- A whole genome as FASTA is searched at about 60 million bases per
  second on two processor cores, which makes about a minute for a human
  genome. Read from the internet, it takes as long as the download of
  900 MB on your connection.
- Sequences shorter than 30 bases are only found where the genome holds
  them unchanged, and a sequence as short as a D gene occurs in many
  places by chance. Look for short genes together with the bases around
  them: `-s sequence_with_flanks` takes the column of `discover alleles` that holds the
  gene with its surroundings.
- A gene that the genome does not hold is matched to its nearest
  relative, with a larger `genome_distance`. For most immunoglobulin
  genes that relative is on the same chromosome.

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
| `--min-signal-log-odds` | 0 | The least log-odds of the signals in a read (column `signal_log_odds`). A read below it is left out: at 0, a read that fits the signals of a D gene no better than random bases. The four signal parts are weighed together, so a gene with an unusual base in one of them is kept. A large negative number, such as -1000, keeps every read. |
| `--min-gene-length`, `--max-gene-length` | 10, 70 | Shortest and longest D gene considered. |
| `--min-heptamer-prob-pre`, `--min-heptamer-prob-post` | 0 (off) | Minimum probability the model gives the heptamer before and after the gene (columns `heptamer_prob_pre`, `heptamer_prob_post`). Off unless given: one unusual base brings a heptamer below 0.05, so such a threshold removes D genes whose heptamer differs from that of the known genes. |
| `-c`, `--min-count` | 10 | Minimum reads for a found D to be reported. |
| `-r`, `--min-ratio` | 0.2 | Minimum ratio to the gene's best allele for a found D to be reported. |
| `--max-reads` | 0 | Use only the first N reads. |

**Output**, one row per D sequence per donor, built like every table of
sequences ([Columns of the result tables](columns.md)):

| Columns | What they are |
|---|---|
| `well`, `case`, `gene`, `allele_name`, `nearest_allele`, `sequence`, `db_distance` | [Identity](columns.md#identity). `sequence` is the D gene found. |
| `count`, `ratio` | [Counts](columns.md#counts). |
| `pre_nonamer`, `pre_spacer`, `pre_heptamer`, `post_heptamer`, `post_spacer`, `post_nonamer` | The recombination signals found on both sides. |
| `signal_log_odds` | Whether the signals of a D gene are there: how many times better the read fits the two heptamers and two nonamers of the model than bases drawn at random, as a power of ten (`--min-signal-log-odds`). See [below](#what-the-model-says-about-a-read). |
| `placement_doubt` | How unsure the model is about where the gene lies in the read, 0 to 1 (`--max-placement-doubt`). |
| `heptamer_prob_pre`, `heptamer_prob_post` | The probability the model gives the seven bases of the heptamer before and after the gene, 0 to 1: the product, over the seven positions, of how often the heptamers it learned from have that base there (`--min-heptamer-prob-pre`, `--min-heptamer-prob-post`). The usual heptamer scores highest; one unusual base lowers it several times. |
| `heptamer_logp_pre`, `heptamer_logp_post` | The natural logarithm of `heptamer_prob_pre` and `heptamer_prob_post`. |
| `log_path_prob`, `log_total_prob` | For diagnostics, natural logarithms: the probability the model gives the read with the gene at the place reported, and summed over every place tried. |
| `gene_count`, `case_count`, `allele_share_of_gene`, … | [The plate](columns.md#the-plate). |
| `copies`, `evidence`, `relation`, `donors_seen`, `carriers`, `segregates`, `usual_parent_ratio` | [Evidence](columns.md#evidence). |
| `expected_errors_mean`, `expected_errors_median` | [Read quality](columns.md#read-quality), over the reads in `count`. |

A row is one sequence in one donor, whatever stands around it. The
signals of a row are those most of its reads show (of versions with as
many reads, the one read first), so a misread base in a signal of one
read does not end up in the table; `signal_log_odds`, `placement_doubt`
and the probabilities are those of the first read with these signals.
`allele_name`, `nearest_allele` and `db_distance` come from `sequence`
alone.

#### What of the signals is used

A recombination signal is a nonamer, a spacer of twelve bases and a
heptamer. The model holds all three on both sides of the gene, and uses
them for two things:

- **Where the gene lies in a read** is decided by everything: the bases
  of nonamers, spacers and heptamers, and the length and bases of the
  gene. Of all places the row of parts could lie at, the best is
  reported.
- **Whether the read holds a D gene at all** (`signal_log_odds`) is
  decided by the two heptamers and the two nonamers alone, each pair
  twelve bases apart. The length of a spacer counts, its bases do not.

#### What the model says about a read

The model answers two questions about a read, and they are different
questions.

**Are the signals of a D gene there?** `signal_log_odds` holds the two
heptamers and the two nonamers of the model, twelve bases and a gene
apart, against bases drawn at random. It is a power of ten: 0 means the
read fits the signals as well as random bases do, 3 a thousand times
better, 12 a million million times better; below 0 it fits random bases
better. A base that the known genes never show at its place costs about
4. The spacers and the gene itself do not count: they differ from one D
gene to the next, the model knows them only from the known genes of the
plate, and a gene that is not among those would be held against them.
Reads below 0 are left out (`--min-signal-log-odds`); the command says
how many were kept. One base that the known genes never show costs about
4 of the 10 to 14 a D gene usually has, so a gene with an unusual
heptamer stays well above 0, while reads of other genes lie far below.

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
| `examples` | The number of training examples behind the model: known D alleles with their signals, as the donors show them. |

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
  `discover alleles` (columns `case`, `allele_name`, `sequence` and
  `count`; `well` is used when it is there).
- `judged.tsv`: where to write the table with the answers (`.gz` is
  added).

| Option | Default | What it is for |
|---|---|---|
| `--min-overlap` | 10 | Bases the two sequences must have in common where they are joined. Copying changes from one fragment to another only where the two are alike. |
| `--max-parent-ratio` | 0.25 | The most reads a chimera has beside the rarer of its two sequences, as a share. Up to this share the sequence can be a chimera, with twice the share or more it is none, between the two it is unclear. |
| `--min-probability` | 0.5 | The least probability of being a chimera that the bases of a sequence must give (question 4 below). A sequence below it that is a chimera by the other three questions is unclear. With 0 the bases are not asked. |

**How the answer is reached**

Three questions are asked of every sequence, in this order.

1. *Is it built like a chimera?* In a donor, the sequence must be
   identical to one sequence from its first base up to some base, and
   identical to another sequence from some base to its last, and the two
   stretches must share at least `--min-overlap` bases. Both of these
   sequences must have more reads in that donor than the sequence
   itself: a chimera is made from them. They may be alleles of the same
   gene or of different genes. A sequence with a base that neither of
   the two has at its place is not built like a chimera.
2. *Do all its donors have the two sequences?* A chimera is made in a
   well from what is there. If one donor has the sequence without two
   such sequences, the sequence exists on its own, and the answer is
   `no`.
3. *How many reads does it have beside them?* A chimera is a
   by-product. Its reads are divided by the reads of the rarer of the
   two sequences, in every donor that has both, and the median is
   taken. Up to `--max-parent-ratio` the answer is `yes`; with twice
   that or more it is `no`, because that is as much as an allele has;
   between the two it is `unclear`.

The order matters, because alleles of one gene differ in few bases and
share the positions in which they differ. Being built like a chimera is
therefore common among real alleles: of the 561 IGHV alleles of KIARVA
1.0.0, 230 are the beginning of one other allele of their gene joined to
the end of another. Question 1 alone would call them all chimeras.
Questions 2 and 3 are what tells a chimera from an allele: where the
sequence is found on the plate, and how much there is of it.

**Output**: the input rows with these columns added.

| Column | Meaning |
|---|---|
| `chimera` | `yes`, `no` or `unclear`: one answer for the sequence, the same in all its rows. |
| `chimera_reason` | A sentence that says what the answer rests on, with the numbers. |
| `chimera_in_donor` | The answer for this donor alone. A sequence that exists on its own (`chimera` is `no`) can still be a chimera in the donors that have its two sequences; there this column says `yes`. |
| `chimera_start`, `chimera_end` | The sequence it starts like and the sequence it ends like, by name. Empty for a sequence that is never built like a chimera. |
| `chimera_overlap` | The bases between the two parts in which the two sequences are alike. |
| `chimera_donors` | Donors that have the sequence together with two sequences it could be joined from. |
| `chimera_other_donors` | Donors that have the sequence without two such sequences. |
| `chimera_parent_ratio` | Its reads beside those of the rarer of the two: the median over the donors of `chimera_donors`. |
| `chimera_probability` | The probability, from its bases alone, that it is a chimera of sequences with more reads in the donor (0 to 1): the median over the donors of `chimera_donors`. Empty for a sequence that is never built like a chimera. |

**Good to know**

- The command sees the sequences that are in the table. A sequence it
  could be joined from that was left out of the table by a threshold
  counts as missing. With the usual thresholds of `discover alleles`, a
  chimera with a few percent of the reads of its alleles is not in the
  table at all; the ones that are reported are those of wells with few
  reads, or of plates amplified for many cycles.
- A sequence that differs in a single base from a sequence with more
  reads can be built like a chimera by chance, when another sequence of
  the donor has that base. Its bases cannot tell a chimera from an
  error of copying or reading, so it is `unclear`, and its reason names
  the sequence and the number of bases. Either way it was most likely
  made in the well: it has few reads, and it is never found without the
  sequence it is so close to.
- Two alleles that differ at one or two bases have chimeras that are a
  single base from one of them. These are `unclear` for the same
  reason, also when they are found in many donors.
- Nothing is removed. To leave out the chimeras, filter the table on
  the column `chimera`.

## analyze genotype

Decides per donor and gene whether the donor is homozygous or
heterozygous, from a table of alleles with counts (normally the output of
`search exact`).

```
immunediscover analyze genotype exact.tsv.gz genotypes.tsv
```

| Option | Default | What it is for |
|---|---|---|
| `--case-column` | case | Column with the donor. |
| `--allele-column` | allele_name | Column with the allele name. |
| `--gene-column` | gene | Column with the gene. |
| `-c`, `--min-count` | 5 | Alleles with fewer reads are ignored. |
| `-r`, `--min-ratio` | 0.1 | Minimum reads of the second allele relative to the first for the donor to be called heterozygous. |
| `-f`, `--novel-fasta` | none | FASTA of new alleles; marks them in the result. |

**Output**, one row per donor and gene:

| Column | Meaning |
|---|---|
| `case`, `gene` | Donor and gene. |
| `genotype` | `homozygous` (one allele passes), `heterozygous` (two) or `more than two alleles`. One allele is also what a donor shows who lacks the gene on one chromosome; more than two point to a duplicated gene, to reads from another well, or to an error that passed. |
| `allele_1`, `allele_2` | The two alleles, most reads first (`allele_2` empty if homozygous). |
| `count_1`, `count_2` | Their reads. |
| `share_1`, `share_2` | Their shares of the gene's reads. |
| `ratio` | `count_2` / `count_1`. |
| `total_count` | Reads of the gene in the donor. |
| `other_alleles` | Further alleles seen, if more than two. A sign of a duplicated gene or of contamination. |
| `novel_1`, `novel_2` | Whether the alleles are in `--novel-fasta`. |

---

## analyze cooccurrence

Finds alleles that tend to be carried by the same donors (for example
alleles of neighbouring genes inherited together).

```
immunediscover analyze cooccurrence exact.tsv.gz pairs.tsv
immunediscover analyze cooccurrence exact.tsv.gz pairs.tsv --clusters-output groups.tsv
```

Two alleles of genes that lie close on a chromosome are inherited in one
piece and turn up in the same donors. The command compares every pair of
alleles over the donors; [the web app](web-app.md#alleles-carried-together)
draws the result as groups of alleles along the locus.

| Option | Default | What it is for |
|---|---|---|
| `--case-column` | case | Column with the donor. |
| `--allele-column` | allele_name | Column with the allele name. |
| `-m`, `--min-donors` | 2 | Alleles in fewer donors are left out. |
| `--cluster-method` | components | How alleles are grouped: `components`, `complete`, `average` or `single`. |
| `--min-phi` | 0.5 | Smallest correlation between alleles over the donors (`phi` of the pairs, 0 to 1) for them to be grouped. |
| `--min-cluster-size` | 3 | Smallest group reported. |
| `--clusters-output` | none | File for the groups. |
| `--show-pairs` | off | Print the pairs of alleles that go together at least as strongly as `--min-phi` (the first 20, and how many there are). |

**Output** table of pairs, one row per pair of alleles that share a donor:

| Column | What it holds |
|---|---|
| `allele_a`, `allele_b` | The two alleles. |
| `donors_a`, `donors_b` | Donors that carry the first, the second. |
| `donors_both` | Donors that carry both. |
| `donors_both_expected` | Donors that would carry both if the two alleles had nothing to do with each other: `donors_a` x `donors_b` / all donors. |
| `phi` | Correlation between the two over the donors (the phi coefficient of carrying one and carrying the other), -1 to 1: 1 for alleles always in the same donors, 0 for alleles together as often as chance brings about, below 0 for alleles that avoid each other (as two alleles of one gene do). |
| `jaccard` | Donors with both / donors with either. |
| `p_value` | Probability that two alleles carried by this many donors share at least `donors_both` donors by chance. |
| `q_value` | `p_value` adjusted for the number of pairs compared (Benjamini-Hochberg), pairs without a shared donor included. Pairs at 0.05 or below are unlikely to be chance. |

Donors are counted among those that carry at least one allele that passed
`--min-donors`.

**Output** `--clusters-output` file, one row per allele: `group_id`, `allele`,
`donors` (list), `n_donors`.

---

## table

Small tools for tables, so that results can be combined without a
spreadsheet. All read tab-separated tables, gzipped or not, and write a
gzipped table (`.gz` is added to the output name), except `table
to-fasta`.

| Command | What it does |
|---|---|
| `table select` | Keep some of the columns. |
| `table filter` | Keep the rows in which a column matches a pattern or a number. |
| `table sort` | Sort the rows. |
| `table unique` | Keep one row per distinct combination of columns. |
| `table count` | Count the rows of every group. |
| `table transform` | Rewrite the text of a column. |
| `table left-join`, `table outer-join` | Join two tables on key columns. |
| `table collect` | Put many tables with the same columns one under the other. |
| `table to-fasta` | Write the sequences of a table as a FASTA file. |
| `table exclude` | Remove the rows whose name or sequence is in a FASTA file. |

### table select, table unique, table sort

```
immunediscover table select novel.tsv.gz short.tsv -c case,allele_name,count
immunediscover table unique novel.tsv.gz alleles.tsv -c allele_name
immunediscover table sort novel.tsv.gz sorted.tsv -c allele_name,case
```

| Option | What it is for |
|---|---|
| `-c`, `--columns` | The columns, comma-separated. For `sort` the first counts most. |
| `-d`, `--descending` | `sort` only: largest first. |

### table filter

```
# only sequences not in the database
immunediscover table filter novel.tsv.gz new.tsv -c allele_name --pattern "_S"

# calls with at least one copy
immunediscover table filter novel.tsv.gz strong.tsv -c copies --operator ">=" --threshold 0.8
```

| Option | What it is for |
|---|---|
| `-c`, `--column` | The column to look at. |
| `--pattern` | For text: keep the rows in which the column matches this pattern (regular expression). |
| `--operator` | For numbers: `<`, `<=`, `>=` or `>`, in quotes. Needs `--threshold`. |
| `--threshold` | For numbers: the value the column is compared with. |

### table count

```
# in how many donors was each sequence found?
immunediscover table count new.tsv.gz per_allele.tsv -g allele_name -k gene -c n_donors
```

| Option | Default | What it is for |
|---|---|---|
| `-g`, `--group-by` | | Columns that define a group, comma-separated. |
| `-k`, `--keep-columns` | all others | Other columns to keep; the value of the first row of the group is taken. |
| `-c`, `--count-column` | count | Name of the column with the number of rows. |

### table transform

```
# Donor_12 becomes D12
immunediscover table transform exact.tsv.gz renamed.tsv -c case -p "^Donor_" -r D
```

| Option | What it is for |
|---|---|
| `-c`, `--column` | The column to rewrite. |
| `-p`, `--pattern` | What to look for (regular expression). Parts in brackets can be used in the replacement. |
| `-r`, `--replacement` | What to put in its place; `\1`, `\2` stand for the bracketed parts. |
| `--new-column` | Also put the bracketed parts that matched into a new column of this name. |

### table left-join, table outer-join

`left-join` keeps all rows of the first table, `outer-join` all rows of
both.

```
immunediscover table left-join novel.tsv.gz donors.tsv joined.tsv -k case
```

| Option | What it is for |
|---|---|
| `-k`, `--keys` | Columns that must be equal for two rows to be joined, comma-separated. |
| `--left-keys`, `--right-keys` | The key columns of each table, when they are named differently. |
| `--left-prefix`, `--right-prefix` | Text put in front of the names of the other columns of each table. |
| `--left-select`, `--right-select` | Columns to take from each table (default: all). |

### table collect

```
# several plates into one table
immunediscover table collect "plates/*_novel.tsv.gz" all_novel.tsv
```

The pattern, in quotes, says which files to take; `*` stands for any
text. All files must have the same columns. The column `file` is added
and says where each row came from. The command stops when no file
matches.

### table to-fasta

```
# new alleles found in at least two donors
immunediscover table to-fasta novel.tsv.gz novel.fasta --name-pattern "_S" --min-cases 2
```

| Option | Default | What it is for |
|---|---|---|
| `-n`, `--name-column` | allele_name | Column with the names. |
| `-s`, `--sequence-column` | sequence | Column with the sequences; several, comma-separated, are joined in the order given. |
| `-d`, `--description-column` | none | Column whose text is written after the name. |
| `--name-pattern` | none | Write only sequences whose name matches this pattern. |
| `--strip-pattern` | none | Remove what matches this pattern from the names. |
| `--description-pattern` | none | Write only sequences whose description matches this pattern; the part the brackets of the pattern enclose is written after the name. |
| `--min-cases` | 1 | Write only sequences found in at least this many donors. |
| `--case-column` | case | Column with the donor, for `--min-cases`. |
| `--unique-sequences` | off | Write every sequence once, under the first name it has in the table. |
| `--no-sort` | off | Keep the order of the table instead of sorting by name. |

### table exclude

```
immunediscover table exclude novel.tsv.gz remaining.tsv known.fasta
```

Removes the rows whose name or whose sequence is in the FASTA file.

| Option | Default | What it is for |
|---|---|---|
| `-n`, `--name-column` | allele_name | Column with the names. |
| `-s`, `--sequence-column` | sequence | Column with the sequences. |

---

## fasta

| Command | What it does |
|---|---|
| `fasta merge` | Joins FASTA files into one, keeping every distinct sequence once. |
| `fasta diff` | Compares FASTA files by sequence and prints what they share and what is in one only. |
| `fasta add-hash` | Prints a FASTA file with `_S` and four digits added to every name. |

```
immunediscover fasta merge IGHV_plus.fasta IGHV.fasta novel.fasta
immunediscover fasta diff IGHV_old.fasta IGHV_new.fasta
immunediscover fasta add-hash alleles.fasta > named.fasta
```

Options of `fasta merge` (the output comes first, then the files to
merge; every file must exist):

| Option | What it is for |
|---|---|
| `--prefer-last` | When files name the same sequence differently, take the name of the last file. Without it the first name is kept. |
| `--strip-pattern` | Remove what matches this pattern from the names. |
| `--add-source-prefix` | Put the name of the file in front of each sequence name. |
| `--no-sort` | Keep the order of the files instead of sorting by name. |

`fasta add-hash` derives the digits from the sequence, so the same
sequence always gets the same suffix.

---

## completions

Prints a script that lets the shell complete commands, options and the
values of options with the Tab key:

```
immunediscover completions bash
```

`bash` and `zsh` are supported. How to switch it on for good is described
under [installing](install.md#completing-commands-with-the-tab-key).
