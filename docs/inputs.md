# Input files

All tables are tab-separated text (TSV) with a header line. Files ending
in `.gz` are read and written compressed; most commands add `.gz` to the
output name themselves.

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
| `case` | Donor identifier. Free text; it is carried into every later table. |

```
forward_index	reverse_index	case
TTGGAAATAG	CAACGGGCAC	D1
ACCTGGTTCA	GGTACATTGC	D2
```

The row number becomes the `well` (the first donor row is well 1). Give
every well its own row even if two wells hold the same donor: results are
kept per well and donor.

**The same donor in two wells.** Two rows with the same `case` are two
wells of one donor. What that means is the same in every command:

- What is measured is measured in the well: the reads of a sequence,
  its `ratio`, `copies` and `evidence`, and the read quality are those
  of one well, and the tables have a row for each well.
- Where donors are counted or compared, a donor is a `case`: the two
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
It takes no read, and the wells after it keep their numbers.

How the indices are compared with a read:

- Both must stand in the read exactly as written in the sheet, in upper
  case: the forward index as the first bases of the read, the reverse
  index as its last bases (as they are read there, not turned around). A
  read with a reading error in an index is not given to a donor; such
  reads are counted and kept in a file of their own.
- A read is given to the first row whose two indices it carries.
- An index may be a regular expression, for example `ACG[AT]TCA` for an
  index with two variants.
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
| `case` | Donor identifier. |
| `name` | Name of the read. |
| `genomic_sequence` | The sequence of the read. |
| `expected_errors` | The expected number of errors of the read; may be empty or missing. `search exact` and `discover alleles` summarise it per row of their tables ([how well a sequence was read](discover-alleles.md#how-well-a-sequence-was-read)). |

You can also build this table yourself from already separated samples, as
long as it has the first four columns.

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

- Use one database per gene type (V, D, J) and run the commands once for
  each.
- For human IGH, [KIARVA](https://kiarva.scilifelab.se/) offers the V, D
  and J alleles of 2486 individuals for download ("Genomic coding
  sequence"); the [web app](web-app.md#known-alleles) comes with them.
- Sequences should cover the same region as your amplicon (the coding
  region without the recombination signal).
- A name containing `_S` and digits marks an allele that was itself found
  by this program (see `fasta add-hash`).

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

- `--allele-thresholds`: allele names with the minimum `allele_share_of_gene` each must reach.
- `--gene-thresholds`: gene names with a `gene_share_of_case` limit for each.

## Heptamer list: JSON

Used by: `search heptamer` (default file name `heptamers.json`).

The accepted heptamer sequences per chain:

```
{"IGHV": ["CACAGTG", "CACAATG", "CACAGAG"],
 "IGKV": ["CACAGTG", "CACACTG"],
 "IGLV": ["CACAGTG", "CACGGTG"]}
```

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
it belongs to. It understands the three usual ways of writing them:

| Source | Header | Chromosome |
|---|---|---|
| UCSC | `>chr14`, `>chr14_KI270846v1_alt` | 14 |
| NCBI | `>NC_000014.9 Homo sapiens chromosome 14, GRCh38.p14 Primary Assembly` | 14 |
| Ensembl | `>14 dna:chromosome chromosome:GRCh38:14:...` | 14 |

Alternate loci and unlocalised pieces of a chromosome count as that
chromosome. Records that belong to no chromosome (unplaced pieces) count
as elsewhere.

## Tables for `analyze`

- `analyze haplotypes`: any table with a donor column and an allele
  column (defaults `case` and `allele_name`, as in the tables of
  `search exact` and `discover alleles`).
- `analyze chimera`: the output of `discover alleles`, or any table
  with the columns `case`, `allele_name`, `sequence` and `count`
  (`well` is used when it is there). With `--error-rate-from-plate`
  the table must also show from which share of the reads of its gene on
  a sequence was reported: it needs the column `ratio`, or else `gene`,
  and must not have been made with `--absorb-errors`
  ([why](commands.md#the-error-rate-of-the-plate)).
- `analyze genotype`: the output of `search exact`, or any table with
  donor, allele, gene and `count` columns. `count` is the number of
  reads of the allele in the well, and no row may leave it empty. With
  the columns `sequence` and `well` the command also knows which rows
  are the same allele and which wells belong to one donor; without
  them an allele is told by its name and every donor is one well.
