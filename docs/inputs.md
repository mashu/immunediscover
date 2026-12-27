# Input files

## Tables

Every table the program reads or writes is tab-separated text, plain
or compressed with gzip. Whether a file that is read is compressed is
seen from its content, whatever its name. A file is written compressed
when its name ends in `.gz`, and under no other name; most commands add
`.gz` to the name of a table they write.

- **The first line names the columns.** Every column has a name, and no
  two columns have the same: a table with an empty name, or with one
  name twice, is refused with the names.
- **Every further line is a row**, with as many cells as the first line
  has names. A line with more or fewer cells is refused with the number
  of the line: nothing is guessed about which cell is missing. An empty
  line in a table of several columns is such a line; in a table of one
  column it is a row whose cell is empty.
- **A cell is the text between two tabs**, as it stands. A quote (`"`)
  is a character like any other and is neither taken away nor added. A
  cell cannot hold a tab or the end of a line, and a command that would
  write one stops instead. The [table commands](commands.md#table) write
  every cell they did not change exactly as they read it.
- **A line ends** with a line feed, or with a carriage return and a
  line feed, as files from Windows do. A file whose lines end with a
  carriage return alone (the "Macintosh" text of some spreadsheet
  programs) is refused, and the message says so and what to save it as.
- The text is UTF-8. A byte-order mark at the start is passed over; a
  file in another encoding is refused with the first line that shows
  it.

A table has its first line once. Tables written one after another
(`cat plate1.tsv plate2.tsv`, or the same with two `.gz` files) have it
again in the middle: a line that repeats the first line of a table of
several columns is left out, and the command says how many such lines
there were. To put the tables of several plates into one, use
[`table collect`](commands.md#table-collect), which also says which row
came from which file. (So a row of such a table cannot hold the names
of the columns in every column: a command that would write one stops.)

The [index sheet](#index-sheet-which-indices-belong-to-which-donor) is
the one table that may be comma-separated instead, because it is
written by hand in a spreadsheet program. Every other table that is
comma-separated is refused, with the advice to save it as tab-separated
text.

The [web app](web-app.md#files-and-downloads) shows a table by the same
rules: each cell as it stands, and a table the program refuses is not
shown, with the reason.

## FASTA files

A FASTA file is a list of records: a line that starts with `>` and
holds the name, and under it the sequence, on one line or on several.
Capital and small letters are the same base everywhere: sequences are
compared as sequences. A byte-order mark at the start of the file is
passed over. As for tables, a file that is read may be compressed with
gzip whatever its name, and a file is written compressed when its name
ends in `.gz`.

The commands that compare, merge and name sequences (`fasta merge`,
`fasta diff`, `fasta add-hash`, `table exclude --fasta` and `table
to-fasta --not-in`) check every record when they read it: it has a
name, it has a sequence, and the sequence is written in A, C, G and T,
with N for a base that is not known. A record without a name or without
a sequence, or with any other character in its sequence (a blank, the
dots and dashes of an alignment, a letter such as R for "A or G"), is
refused with its number and the character: such a sequence is equal to
no other and is found in no read.

A FASTA file that holds no record is a **FASTA file without
sequences**. [`table to-fasta`](commands.md#table-to-fasta) writes one
for a plate on which nothing new was found, and the commands that
compare, merge and name sequences take it as that:
[`fasta merge`](commands.md#fasta) adds nothing from it, `fasta diff`
finds nothing in it, `table exclude --fasta` and `table to-fasta
--not-in` take nothing out for it. A database to search with must hold
an allele.

## Reads from the sequencer

Used by: `preprocess merge-pairs`, `preprocess demultiplex`.

Reads of amplicons from **genomic DNA**, one library per plate. Plain or
gzipped.

- **Paired-end run:** two FASTQ files, the first reads (`..._R1_...`) and
  the second reads (`..._R2_...`) of the same fragments in the same
  order. Merge them first with
  [`preprocess merge-pairs`](merge-pairs.md); its output is what
  `preprocess demultiplex` reads.
- **Single-end run:** one FASTQ file; it goes to `preprocess demultiplex`
  as it is.

A gzipped file that was cut off is refused. One kind of cut cannot be
seen for certain: programs of sequencing instruments write gzip in
blocks, some with an empty block at the end and some without, so a file
without it is complete or was cut off exactly between two blocks. Such a
file of reads is read, with a warning; compare its size or checksum with
the original if it was copied. (Tables of this program always have the
block, and one without it is refused.) Give a file and not a pipe: the
files are read more than once.

`preprocess demultiplex` needs one read per fragment, covering the
fragment from end to end: every read starts with the index of its well
(forward) and ends with the second index (reverse). It reads FASTQ, or
FASTA when the qualities were not kept.

## Index sheet: which indices belong to which donor

Used by: `preprocess demultiplex`.

Exactly three columns, in this order:

| Column | Content |
|---|---|
| `forward_index` | Index sequence at the start of the read. |
| `reverse_index` | Index sequence at the end of the read. |
| `donor` | Donor identifier. Free text; it is carried into every later table. |

```
forward_index	reverse_index	donor
TTGGAAATAG	CAACGGGCAC	D1
ACCTGGTTCA	GGTACATTGC	D2
```

The row number becomes the `well` (the first donor row is well 1). Give
every well its own row even if two wells hold the same donor: results are
kept per well and donor.

Up to version 0.17.0 the third column was called `case`. A sheet with
that name is refused with what it is called now: write `donor` in its
first line ([Names of earlier versions](columns.md#names-of-earlier-versions)).

Save the sheet as tab-separated text, as above, or as comma-separated
text (CSV): when the first line of the sheet holds no tab, its cells
are read as separated by commas. In a comma-separated sheet a cell may
stand in quotes, as spreadsheet programs write a cell that holds a
comma (`"Smith, J"`), with two quotes for a quote inside it. In a
tab-separated sheet a quote is a character of the cell, as in every
table.

**The same donor in two wells.** Two rows with the same `donor` are two
wells of one donor. What that means is the same in every command:

- What is measured is measured in the well: the reads of a sequence,
  its `ratio`, `copies` and `evidence`, and the read quality are those
  of one well, and the tables have a row for each well.
- Where donors are counted or compared, a donor is a name in `donor`: the two
  wells are one donor in `donors_seen`, `carriers` and `segregates`, in
  the donors that `analyze chimera` counts, and in `analyze
  haplotypes`. `analyze genotype` gives the donor the reads of both
  wells.
- Reads that end up in a well they do not belong to are a matter of
  wells: [possible spill-over](commands.md#possible-spill-over) is
  worked out for each well by itself.

[Columns of the result tables](columns.md#a-donor-in-two-wells) says the
same for every column.

Write the rows in the order of the plate, along its rows: A1 to A12,
then B1 to B12, and so on to H12. The program does not need this order,
but the [web app](web-app.md) draws the plate from it: row 1 of the
sheet is drawn as A1, row 13 as B1. A sheet with more than 96 rows fills
further plates. The step "Split reads into donors" of the web app offers
a template to fill in, with a row for every well in this order.

A row whose indices are left empty stands for a well that is not used.
It takes no read, and the wells after it keep their numbers. A blank
line is such a row as well: it is not passed over. Blank lines after the
last row are no rows. The first line names the columns, as in every
table: a sheet that starts with a blank line is refused, and the message
says so. A cell of a comma-separated sheet does not run over two lines:
a quote that is not closed in its line is refused, and so is text after
the closing quote of a cell.

The [web app](web-app.md#where-a-sequence-lies-on-the-plate) reads the
sheet by the same rules when it draws the plate: a sheet the program
refuses is not drawn, and the page says why.

How the indices are compared with a read:

- Both must stand in the read as written in the sheet: the forward index
  as the first bases of the read, the reverse index as its last bases
  (as they are read there, not turned around). A read with a reading
  error in an index is not given to a donor; such reads are counted and
  kept in a file of their own. Capital and small letters are the same,
  in the sheet and in the reads.
- An index is written in the bases A, C, G and T. A place that may hold
  one of several bases is written with the letter for them: `ACGWTCA`
  is an index with A or T at its fourth place. The letters are R (A or
  G), Y (C or T), S (C or G), W (A or T), K (G or T), M (A or C), B
  (not A), D (not C), H (not G), V (not T) and N (any base, also one
  the instrument could not read). Nothing else may stand in an index.
  It is not a pattern: a sheet with `ACG[AT]TCA` or `AAAA|CCCC` is
  refused, with the row and the character.
- Every well needs a pair of indices of its own, so that a read belongs
  to one row whatever the order of the rows. A sheet in which one read
  could be given to two rows is refused, and the message names the two
  rows: they have the same pair of indices, or the index of one is the
  beginning (forward) or the end (reverse) of the index of the other.
  Rows without indices are never such a pair.
- A row may not be another row turned round: the reverse index of the
  one, read from its other end (its reverse complement), the forward
  index of the other, and the other way round. A read of the one donor
  that lies the other way, as a library with fragments in both
  directions has them, would then be a read of the other. In every other
  sheet such reads are turned round and given to their donor. Such a sheet
  is refused, and the message names the two rows; for reads with an
  array index before the forward index it serves, because turned round
  they do not start with the array index.
- A row may be itself turned round (`AACCGGTG` with `CACCGGTT`): a read
  of it that lies the other way carries the same pair. It is given to
  its own donor, but as it lies, and no later step finds an allele in
  it. The command warns of such rows; in a library whose fragments all
  lie one way they do no harm.
- A row with one index but not the other, and a row with indices but no
  donor (or a donor of blanks only), are refused. So are two donors whose
  names differ only in blanks before or after them: `D1` and `D1 ` would
  be two donors in every table.
- For a library with an array index before the forward index, see
  `--forward-array-index` of
  [`preprocess demultiplex`](commands.md#preprocess-demultiplex)
  (`auto` finds out from the reads whether they have an array index, and
  uses the most common one).

## Demultiplexed reads

Written by `preprocess demultiplex`; used by `search exact`,
`search heptamer`, `discover alleles`, `discover dgenes`.

| Column | Content |
|---|---|
| `well` | Well number (row of the index sheet). |
| `donor` | Donor identifier. |
| `name` | Name of the read. |
| `genomic_sequence` | The sequence of the read. |
| `expected_errors` | The expected number of errors of the read; may be empty or missing. `search exact` and `discover alleles` summarise it per row of their tables ([how well a sequence was read](discover-alleles.md#how-well-a-sequence-was-read)). |

You can also build this table yourself from already separated samples, as
long as it has the first four columns.

Every read has a name of its own, and reads are told apart by their
names. `preprocess demultiplex` writes no table that breaks this: it
refuses reads without a name and a second read under a name it has
given to a donor.

- A row that repeats an earlier row (the same name, well, donor and
  bases) is the same read written again. It is left out, so that a read
  is counted once, and a warning says how many rows that were: most
  likely the same reads were given twice when the table was made. Bases
  are compared in upper case.
- A row with the name of an earlier row and another well, donor or
  sequence is a second read under that name. It is refused, with its
  line: leaving one of the two out would lose reads of a donor, and
  nothing in the table says which. This is what the two reads of a pair
  look like when the table is made from pairs that were not merged
  (merge them first, with `preprocess merge-pairs`), and what reads of
  two runs or two donors look like when they were numbered alike (put
  the run or the donor before the name).

Every row needs its well, its donor, its name and its bases. A row that
lacks one of them is refused, with the line and the column: a read
without a donor would otherwise become a donor without a name. The same
holds in every command that reads this table, `search nearest` included.

## Allele database: FASTA

Used by: `search exact`, `search heptamer`, `discover alleles`,
`discover dgenes`.

One record per known allele. The name must have the form `GENE*ALLELE`,
for example `IGHV1-69*01`: everything before the `*` is taken as the gene,
and alleles of one gene are compared with each other.

```
>IGHV1-69*01
CAGGTGCAGCTGGTGCAGTCTGGGGCT...
>IGHV1-69*02
CAGGTCCAGCTGGTGCAATCTGGGGCT...
```

The name of an allele is the first word of its line. A file as
IMGT/GENE-DB hands it out can be given as it is: there the first word
is made of fields separated by `|`
(`>M99641|IGHV1-18*01|Homo sapiens|F|V-REGION|...`), and the allele is
named by the first of these fields that has the form `GENE*ALLELE`,
here `IGHV1-18*01`. The command says so when it reads such a file.
Every command that reads a FASTA file of alleles names them this way.

- Use one database per gene type (V, D, J) and run the commands once for
  each.
- For human IGH, [KIARVA](https://kiarva.scilifelab.se/) offers the V, D
  and J alleles of 2486 individuals for download ("Genomic coding
  sequence"); the [web app](web-app.md#known-alleles) comes with them.
- Sequences should cover the same region as your amplicon (the coding
  region without the recombination signal).
- A name containing `_S` and digits marks an allele that was itself found
  by this program (see `fasta add-hash`).
- Write the sequences out in A, C, G and T, in capital or small letters.
  `N` stands for a base that is not known: it says nothing about the
  allele at its place, and agrees with no base of a read. `search exact`
  and `search heptamer` look for the alleles as they stand, so an allele
  with an `N` cannot lie unchanged in a read: it is not looked for, and
  the command names it.
- `search exact` takes two names with the same sequence for one allele
  and reports its reads under the name that stands first.

The file is read strictly, because results are reported by name and an
entry that is read wrongly could not be told apart afterwards. Nothing
is left out or mended with a warning; a file that breaks one of these
rules is refused, with the line and what to change:

- A line that begins with `>` is a name line, whatever follows. A `>`
  anywhere else is refused: a name line that begins with a blank would
  otherwise be read as bases of the allele above it, and two alleles
  would be lost. So are letters before the first name line.
- Every allele has a name, written directly after the `>`, and a
  sequence. A name has a gene before its `*`: `*01` is refused. A name
  without a `*` is taken for a gene with this one allele, and the
  command says so: what is worked out by gene (the share of an allele
  among the reads of its gene, the genotype) is then worked out for the
  allele alone.
- Every name stands once, also with the same sequence a second time.
- A sequence holds A, C, G, T and N alone. Another letter is refused
  with the name of the allele, the letter and its place: the gaps of an
  alignment (`.` and `-`), and the letters that stand for several bases
  (`R`, `Y`, …), which no read can show.
- Blanks around the letters of a line, empty lines, Windows line ends and
  a mark of the encoding at the start of the file (a byte order mark)
  are no part of anything. A file whose lines end with carriage returns
  alone (an old Mac format) is refused.

The [web app](web-app.md#where-a-new-sequence-differs) reads the file of
known alleles by the same rules when it lays a new sequence beside its
nearest allele: a file the program refuses is refused there too, and the
page says why.

## Pseudogenes: FASTA (optional)

Used by: `discover alleles --pseudogenes`.

Same format as the database. Reads that resemble one of these more than
any allele are discarded.

## Per-allele and per-gene limits (optional)

Used by: `search exact --allele-thresholds` and `--gene-thresholds`.

Two columns, `name` and `ratio`:

```
name	ratio
IGHV1-2*02	0.6
```

- `--allele-thresholds`: allele names with the minimum `allele_share_of_gene` each must reach. The alleles listed are held to it instead of `--min-ratio` and `--min-full-ratio`.
- `--gene-thresholds`: gene names with the minimum `gene_share_of_donor` each must reach.

In both tables the name of a gene stands for all its alleles, and the
name of an allele for that allele alone; an allele that is listed itself
takes its own entry before that of its gene. The command says which
entries met an allele of the result.

A table is checked as an option is, before the reads are gone through,
and a line that breaks a rule is refused with its number: every name is
an allele of the database, or a gene as its alleles are named before the
`*`, and stands once (of two thresholds for one name neither is the one
that was meant, and the order of the lines would decide); every `ratio`
is a share from 0 to 1, as for `--min-ratio` (`1.5`, `nan` and an empty
cell are refused). Empty lines and further columns are passed over.

## Heptamer list: JSON

Used by: `search heptamer` (default file name `heptamers.json`).

The accepted heptamer sequences per chain:

```
{"IGHV": ["CACAGTG", "CACAATG", "CACAGAG"],
 "IGKV": ["CACAGTG", "CACACTG"],
 "IGLV": ["CACAGTG", "CACGGTG"]}
```

Every heptamer is seven bases, written out in A, C, G and T (in either
case). A list that is empty for the chain asked for, a heptamer of
another length and one with another letter are refused before the reads
are read. Heptamers that differ from a listed one are accepted with
`--max-heptamer-distance`; they need not be listed.

## Genome

Used by: `search genome`.

A genome can be given in these ways:

| What you write | What is read |
|---|---|
| `grch38`, `t2t` or `grch37` | The human genome of that assembly at the UCSC server, with its latest patches: GRCh38.p14, T2T-CHM13 v2.0, GRCh37.p13. Only the regions that hold immunoglobulin genes are fetched ([which regions](commands.md#search-genome)), or the stretches named with `--region`. `hg38`, `hs1`, `chm13` and `hg19` are accepted too. |
| a `.2bit` file, or its address | A genome in the 2bit format, in which any stretch can be read without the rest. All of it is searched, or the stretches named with `--region`. The 2bit file of one of the genomes above, under its own name (`hg38.p14.2bit`, `hs1.2bit`, `hg19.p13.plusMT.2bit`), is searched in its regions with immunoglobulin genes: this is the way to work without a connection. |
| a file name | A FASTA file, plain or gzipped, read from start to end. No index is needed. |
| an address (`https://...`) | A FASTA file on a server, plain or gzipped. It is searched while it arrives and is not stored. |
| `-` | FASTA text from the standard input. |

The program has to tell from the header of each record which chromosome
it belongs to. It understands the three usual ways of writing them, for
whatever chromosomes a genome has: no list of chromosomes is built in,
so the genome of another species works the same (`chr26` of the dog,
`chrZ` of the chicken, `chr2A` of the chimpanzee).

| Source | Header | Chromosome |
|---|---|---|
| UCSC | `>chr14`, `>chr14_KI270846v1_alt`, `>chr14_GL000009v2_random` | 14 |
| UCSC | `>chrUn_KI270302v1` | none |
| NCBI | `>NC_000014.9 Homo sapiens chromosome 14, GRCh38.p14 Primary Assembly` | 14 |
| NCBI | `>NT_187600.1 Homo sapiens chromosome 14 genomic contig, GRCh38.p14 alternate locus group ALT_REF_LOCI_1 HSCHR14_3_CTG1` | 14 |
| NCBI | `>NT_187361.1 Homo sapiens unplaced genomic scaffold, ...` | none |
| Ensembl | `>14 dna:chromosome chromosome:GRCh38:14:...` | 14 |
| Ensembl | `>CHR_HSCHR14_3_CTG1 dna:chromosome chromosome:GRCh38:CHR_HSCHR14_3_CTG1:...` | 14 |
| Ensembl | `>CHR_HG2030_PATCH dna:chromosome ...`, `>KI270728.1 dna:scaffold ...` | none |

Alternate loci and unlocalised pieces of a chromosome count as that
chromosome. Records that belong to no chromosome, or do not say which
(unplaced pieces, a patch of Ensembl named after its issue, the
mitochondrion of an NCBI file), count as elsewhere: a candidate can
have its nearest place there, with an empty `genome_chromosome`, and is
then not kept with `--chromosome`. The mitochondrion is the same
chromosome whether a genome calls it `M` or `MT`.

`--chromosome` must name a chromosome of which something was read. If
none of the records belongs to it, the command stops and lists the
chromosomes the genome has, so that a mistyped number (41 for 14) or a
genome with other names is seen at once.

## Tables for `analyze`

- `analyze haplotypes`: any table with a donor column and an allele
  column (defaults `donor` and `allele_name`, as in the tables of
  `search exact` and `discover alleles`).
- `analyze chimera`: the output of `discover alleles`, or any table
  with the columns `donor`, `allele_name`, `sequence` and `count`
  (`well` is used when it is there). With `--error-rate-from-plate`
  the table must also show from which share of the reads of its gene on
  a sequence was reported: it needs the column `ratio`, or else `gene`,
  and must not have been made with `--absorb-errors`
  ([why](commands.md#the-error-rate-of-the-plate)).
- `analyze genotype`: the output of `search exact`, or any table with
  donor, allele, gene and `count` columns. `count` is the number of
  reads of the allele in the well, and no row may leave it empty. Nor
  may a row leave out its donor or its allele: the `analyze` commands
  refuse a table with such a row and name the line. With
  the columns `sequence` and `well` the command also knows which rows
  are the same allele and which wells belong to one donor; without
  them an allele is told by its name and every donor is one well.
