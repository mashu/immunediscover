# `discover alleles`: finding new alleles

`discover alleles` looks in every donor for sequences that resemble the
alleles of a database without being identical to them, and reports them
together with the known alleles it finds. It is the command to use when
you want to know which alleles a cohort carries that your database does
not have yet.

```
immunediscover discover alleles demux.tsv.gz IGHV.fasta novel.tsv -g V
```

- `demux.tsv.gz`: the reads, one row per read, from
  `preprocess demultiplex` (see [inputs](inputs.md)).
- `IGHV.fasta`: the database of known alleles.
- `novel.tsv`: where to write the result (saved as `novel.tsv.gz`).
- `-g V`: use the settings tuned for V genes (`-g D`, `-g J` likewise).

## What it does, step by step

1. **Learns the surroundings (flanks) of every allele.** For each database allele
   the reads that contain it are collected, and the bases just before and
   after the allele (20 on each side by default) are recorded. Reads are
   then compared with "allele plus surroundings". This anchors both ends
   of the allele, so that a read is not mistaken for a shorter or longer
   allele.
2. **Assigns every read to its most similar allele**, with the aligner
   built into the program (see [Search](#search)). Reads that resemble a pseudogene more (if you give
   `--pseudogenes`) are dropped.
3. **Groups identical reads** within each donor. The number of reads in a
   group is its `full_count`. With `--absorb-errors`, reads one
   difference away from a group are counted with it
   ([reads with a sequencing error](#reads-with-a-sequencing-error)).
4. **Cuts the surroundings off again**, leaving the allele-sized sequence
   (`sequence`), and counts its differences from the database allele
   (`db_distance`).
5. **Counts per allele.** The same allele sequence can sit in slightly
   different surroundings; `count` adds them all up.
6. **Applies the thresholds** (below).
7. **Names the sequences.** An exact match keeps the database name. Any
   other sequence is named after its nearest allele plus `_S` and four
   digits derived from the sequence, for example `IGHV1-69*01_S1234`. The
   same sequence always gets the same name, in every donor and every run.
8. **Adds the evidence columns** (see [evidence](evidence.md)).

Results are per donor: one row per sequence found in a donor. The rest of
the plate is used only to learn the surroundings (step 1) and the rates
behind the evidence (step 8).

## The thresholds that decide what is reported

| Option | Default | What it is for |
|---|---|---|
| `-c`, `--min-count` | 5 | Minimum reads of a sequence in a donor (`count`: all reads that show the sequence, whatever its flanks). Raise it to remove rare errors; lower it for shallow donors. |
| `-r`, `--min-ratio` | 0.1 | Minimum reads of a sequence relative to the best allele of the same gene in the donor (`ratio`). 0.1 keeps sequences with at least a tenth of the reads of the gene's top allele. Errors usually stay far below; an allele on one chromosome next to an allele on the other is near 1. |
| `--min-full-count` | as `--min-count` | Minimum reads that show the sequence with the same flanks (`full_count`). Lower it to keep sequences whose reads are spread over several versions of the flanks. It cannot be larger than `--min-count`. |
| `--min-full-ratio` | as `--min-ratio` | Minimum of those reads relative to the best of the same gene in the donor (`full_ratio`). |
| `-d`, `--max-distance` | 20 | Maximum differences from the database allele. Lower it to keep only close relatives of known alleles. |
| `-l`, `--min-length` | 290 | Minimum length of the part of the read that matches (allele plus surroundings). Removes fragments. Must be much smaller for D and J genes (see presets). |
| `--min-relative-length` | 0.6 | Minimum length of the found sequence relative to the database allele. Removes truncated sequences. |
| `--flank-variants` | 1 | How many versions of the surroundings to report per allele. 1 reports the best supported one. |

At the end of a run a chart shows what every threshold left of the
sequences found, in the order the thresholds are applied:

```
Left after each threshold (rows: a sequence with its flanks in one donor)
  found                         ███████████████████████ 22,411
  after --min-full-count        █▉                       1,837  20,574 removed
  after --min-full-ratio        █▉                       1,837
  after --min-count             █▉                       1,837
  after --min-ratio             █▉                       1,837
  after --min-length            █▉                       1,837
  after cutting off the flanks  █▉                       1,837
  after --max-distance          █▉                       1,837
```

In this example nearly all that was removed had fewer reads than
`--min-full-count`. A threshold further down that removes nearly
everything that is left is the one to reconsider.

### Two levels of counting

A sequence can sit in slightly different flanks in the reads of one
donor. The reads are therefore counted at two levels, and each level has
its own thresholds:

| Level | Columns | Thresholds |
|---|---|---|
| the sequence, whatever its flanks | `count`, `ratio` | `--min-count`, `--min-ratio` |
| the sequence in one version of its flanks | `full_count`, `full_ratio` | `--min-full-count`, `--min-full-ratio` |

Unless you set them, the thresholds of the second level are those of the
first, so one number decides both. Set `--min-full-count` lower (down to
1) when sequences with enough reads in total are lost because their
reads are spread over several versions of the flanks; such sequences are
listed with their donors in `<output>.flank-split.tsv.gz`, and a warning
says how many there are per gene.

`--min-full-count` larger than `--min-count` is refused: the reads with
the same flanks are a part of all reads of a sequence, so `--min-count`
could then never take effect. The two ratios are independent of each
other, and any combination is accepted.

!!! note
    The evidence columns do **not** remove anything. They are there so
    that you can set the count thresholds generously and judge the calls
    afterwards.

## Presets for V, D and J

`-g V`, `-g D` and `-g J` replace the defaults with values that suit the
gene type. Any option you give yourself takes precedence. Show them with
`immunediscover discover alleles -G`:

| Option | default | `-g V` | `-g D` | `-g J` |
|---|---|---|---|---|
| `--flank-before` | 20 | 20 | 40 | 12 |
| `--flank-after` | 20 | 20 | 40 | 12 |
| `-r`, `--min-ratio` | 0.1 | 0.035 | 0.2 | 0.1 |
| `-l`, `--min-length` | 290 | 283 | 5 | 10 |
| `-d`, `--max-distance` | 20 | 14 | 20 | 10 |
| `-c`, `--min-count` | 5 | 5 | 5 | 10 |
| `-e`, `--min-edge` | 0 | 0 | 10 | 0 |
| `--min-coverage` | 0.1 | 0.1 | 0.25 | 0.1 |
| `--min-flank-identity` | 0.75 | 0.62 | 0.5 | 0.75 |
| `--min-relative-length` | 0.6 | 0.5 | 0.6 | 0.6 |

D genes are short, so they need longer surroundings. These values apply
with the built-in aligner and with BLAST alike.

The built-in aligner treats short and long genes the same way and needs
no settings of its own per gene type. With the legacy `--assign-with
blast`, each preset also chooses the settings of `blastn` itself
(`--blast-args`); for D genes that is a more sensitive search for short
matches. `-G` lists them.

## All options

### Files

| Option | What it is for |
|---|---|
| `-p`, `--pseudogenes <FASTA>` | Pseudogenes. Reads that match one of them better than any allele are discarded, so that pseudogenes are not reported as new alleles. |
| `--work-dir <DIR>` | Where intermediate files are kept (default `.immunediscover`): the learned surroundings and, with `--assign-with blast`, the BLAST results, so that a second run does not work them out again. |
| `--ignore-cache` | Ignore what earlier runs stored and work everything out again. Use it after changing the reads or the database in place. |
| `--write-unfiltered` | Also write `<output>.unfiltered.tsv.gz`: every sequence before the thresholds. Useful to see what a threshold removed. |
| `--no-evidence` | Leave out the evidence columns. |
| `--absorb-errors` | Count reads one difference away from a more abundant sequence with that sequence ([reads with a sequencing error](#reads-with-a-sequencing-error)). Off unless given. |
| `--absorb-max-share` | With `--absorb-errors`: the largest group of identical reads that is taken in, as a share of the sequence it goes to (default 0.01). |

### Flanks: the surroundings of the alleles

| Option | Default | What it is for |
|---|---|---|
| `--flank-before` | 20 | Bases recorded before the allele. |
| `--flank-after` | 20 | Bases recorded after the allele. |
| `--flank-max-distance` | 0 | How different a read may be from an allele and still be used to learn its surroundings. 0 uses only reads containing the allele exactly. Raise it (for example to 3) when the database comes from another species or lacks most alleles of your donors, so that no read contains a database allele exactly. |
| `--no-borrowed-flanks` | off | By default an allele that occurs in no read borrows the surroundings of the other alleles of its gene, so that all alleles of a gene are searched alike. This switches the borrowing off. |
| `--min-flank-identity` | 0.75 | How well the recorded surroundings must match the read when they are cut off again (step 4). A sequence whose surroundings match worse is dropped. Lower it if many reads are lost in "failed trimming". |
| `--keep-untrimmed` | off | Keep sequences whose surroundings could not be cut off (their `sequence` and `db_distance` are empty). For troubleshooting. |

When the surroundings of some sequences cannot be cut off, a warning says
how many, why, and which alleles they were assigned to:

```
warning: The flanks of 34 of 3,277 sequences could not be cut off; they are not reported (--keep-untrimmed keeps them).
  In 34 of them a flank matches the read in less than 62% of its bases: a lower --min-flank-identity (now 0.62) accepts such flanks.
  By the allele they were assigned to:
    IGHV1-1*01      12  flank after the allele (12)
    IGHV3-1*01      11  flank after the allele (11)
```

A few such sequences per allele are usually reads that end early or
carry errors in the surroundings. Many for one allele, at one end, mean
that this allele sits in other surroundings in some of your donors than
the ones recorded. `--write-unfiltered` lists every such sequence with
the reason, and `--keep-untrimmed` keeps them in the result for a look.

### Search

| Option | Default | What it is for |
|---|---|---|
| `--min-coverage` | 0.1 | Minimum share of the database allele that the read must cover. |
| `-e`, `--min-edge` | 0 | Minimum bases between the allele and the end of the read. Removes alleles cut off by the read end. |
| `--assign-with` | `builtin` | Which program compares the reads with the alleles: `builtin` (part of immunediscover, nothing else needed) or `blast` (legacy: NCBI BLAST+, which must be installed; see [below](#blast-legacy)). |
| `--blast-args` | megablast settings | Legacy, only with `--assign-with blast`: extra settings passed to `blastn`. Change only if you know BLAST. |
| `-i`, `--min-identity` | 0.7 | For the built-in aligner: how near a read must be to an allele (with its surroundings) to be given to it. 0.7 allows three differences per ten bases, so no read that resembles an allele is left out. Reads further from every allele get no allele. Raising it (for example to 0.9, one difference per ten bases) saves time on plates with many reads that belong to no gene of the database. |
| `--partial-as-novel` | off | A found sequence that is a piece of a known allele normally takes that allele's name. With this flag it is reported as new. |
| `-g`, `--gene` | none | Preset for `V`, `D` or `J`. |
| `-G`, `--show-presets` | | Print the presets and stop. |

#### The built-in aligner

Reads are assigned by the aligner that is part of immunediscover. It is
made for this question: it compares the allele, with its recorded
surroundings, from the first to the last base with the place in the read
where it fits best. A difference at the very end of an allele is
therefore counted, and the sequence is reported at full length. It needs
no installation and gives the same result on every computer. It shows its
progress, the reads handled per second and the time left while it runs,
and the total time at the end. Its assignments are not stored: every run
aligns again. [The built-in aligner](nearest.md) describes how it works.

The built-in aligner gives every read to the nearest allele (fewest differences per base).
A read that holds an allele with its surroundings unchanged is recognised
at once; every other read is compared with the alleles it resembles. No
read is set aside at this step because it is far from the database: a
read is left without an allele only if it differs from every allele in
more than three of ten bases. What is reported is decided afterwards, by
`--max-distance` and the other thresholds.

Reads far from every allele take the most time, because each is compared
with every allele it shares anything with. If a plate holds many of them
and the run is slow, `--min-identity` sets how far a read is followed:

```
immunediscover discover alleles demux.tsv.gz IGHV.fasta novel.tsv -g V --min-identity 0.9
```

With 0.9 a read more than one difference in ten bases away from every
allele (counted over the allele and its recorded surroundings) gets no
allele. Keep it well below what `--max-distance` asks for: with the V preset
(14 differences in an allele of about 300 bases, plus differences in the
40 bases around it) 0.9 leaves room; 0.97 would not.

#### BLAST (legacy)

Before version 0.7.0, and in immunediscover.jl, the reads were assigned by
BLAST. This is still possible, to repeat an analysis that was made that
way:

```
immunediscover discover alleles demux.tsv.gz IGHV.fasta novel.tsv -g V --assign-with blast
```

The command then warns that this is the legacy way. Both programs answer
the same question, which allele a read resembles most, and everything
after that step is the same. They differ at the ends of an allele: BLAST
reports the stretch where read and allele agree best and may stop a few
bases before the end when the last bases differ, so that such a
difference is missed. This matters most when few or no surrounding bases
are recorded (`--flank-before 0 --flank-after 0`) and for short genes.
For new analyses use the built-in aligner.

BLAST+ 2.15 to 2.17 must be installed
([what else is needed](install.md#what-else-is-needed)); its assignments
are stored in the work folder and reused by later runs.

## Reads with a sequencing error

Reads are counted together when they are identical. A read with one
error anywhere, in the allele or in its flanks, is therefore counted
apart, usually alone. In a donor with few reads, or with reads of poor
quality, an allele can lose so many reads this way that it stays below
`--min-count`: four reads show it as it is, a dozen more show it with
one error each at a dozen different places, and it is not reported.

`--absorb-errors` gives such reads back. Within a donor and gene, a
group of identical reads is counted with a more abundant group when

- its sequence, with flanks, is **one difference** away: one base
  changed, missing or added; and
- it is **a single read**, or holds at most 1 % of the reads of the group
  it goes to (`--absorb-max-share`).

Of several groups a read could go to, the most abundant takes it. A
group that was taken in takes in no others, so nothing more than one
difference from a sequence is ever counted with it.

**Reads that show an allele are left alone**, however few they are. A
group is never counted with another sequence when its own sequence,
flanks cut off, is

- an allele of the database, or
- a sequence that passes `--min-count` and `--min-ratio` in another donor
  of the run (a new allele that another donor carries).

One or two reads of a known allele beside many reads of its neighbour
are a trace of that allele (carried over from another well, for
example), not an error of the neighbour; they stay a row of their own
and are judged by the thresholds as before. Reads that show the same
allele as the group they go to and differ only in a flank are not held
back by this. The messages say how many groups were left alone.

The second condition keeps alleles apart. Two alleles of a donor that
differ at one base have reads in similar numbers, many times 1 % of each
other, and both stay. What is taken in is far too rare to pass
`--min-ratio` by itself, as long as `--absorb-max-share` is smaller than
`--min-ratio`.

What changes with the option, and what does not:

| | |
|---|---|
| `full_count`, `count` and the ratios | Include the reads taken in; the thresholds apply to them. |
| `absorbed_reads`, `absorbed_sequences` | New columns: how many of the reads in `count` were taken in, and from how many different read sequences. |
| Sequences reported | Those reported without the option, and those that reach the thresholds only with their reads given back. A sequence can newly pass `--min-count`; it must still pass `--min-ratio`. |
| The evidence columns | Unchanged: they are worked out from the reads as they are, each counted for what it shows. |
| `<output>.absorbed.tsv.gz` | Lists everything that was taken in, with its place. |

The file is how to check a sequence that passes only with the option.
Errors of reading are scattered: the reads taken in differ at many
places, a read or two at each. Many reads that differ at one and the
same place are not that: they may be a further sequence, or an error
made over and over when the fragments were copied.
[The web app draws the places](web-app.md#where-a-new-sequence-differs)
for every new sequence.

The option cannot help a sequence that no read of the donor shows as it
is: there is then no group for the reads with errors to go to.

## The output table

One row per sequence found in a donor. The table is built like every
table of sequences; the shared columns are defined once, in
[Columns of the result tables](columns.md).

| Columns | What they are |
|---|---|
| `well`, `case`, `gene`, `allele_name`, `nearest_allele`, `sequence`, `db_distance` | [Identity](columns.md#identity). **`allele_name` is the column to look at first**: a database name, or `<nearest allele>_S<digits>` for a sequence that is not in the database. `sequence` is what to export as a new allele; `db_distance` 0 means a known allele. |
| `count`, `ratio`, `full_count`, `full_ratio`, `flank_index` | [Counts](columns.md#counts). `count` are the reads of the sequence in any surroundings, `full_count` those in the surroundings of this row. Only `flank_index` 1 appears unless `--flank-variants` is raised. |
| `absorbed_reads`, `absorbed_sequences` | With `--absorb-errors` only: of the reads in `count`, those that show the sequence with one further difference, and the number of different such read sequences. `count` minus `absorbed` are the reads that show the sequence as it is. |
| `sequence_with_flanks` | The sequence with its surroundings, as found in the reads. |
| `differences_with_flanks` | Differences between `sequence_with_flanks` and the database allele with its surroundings. |
| `db_length` | Length of the database allele. |
| `relative_length` | Length of `sequence` relative to `db_length` (`--min-relative-length`). |
| `gene_count`, `case_count`, `allele_share_of_gene`, … | [The plate](columns.md#the-plate), over the sequences reported. |
| `copies`, `evidence`, `relation`, `donors_seen`, `carriers`, `segregates`, `usual_parent_ratio` | [Evidence](columns.md#evidence), explained in [Evidence columns](evidence.md). |
| `expected_errors_mean`, `expected_errors_median` | [Read quality](columns.md#read-quality): how well the reads behind this row were read. See [how well a sequence was read](#how-well-a-sequence-was-read). Empty when the reads table has no `expected_errors`. |

### How well a sequence was read

Every read comes with qualities, and `preprocess demultiplex` turns them
into one number per read: its
[expected number of errors](merge-pairs.md#expected-errors-of-a-read)
(column `expected_errors` of the reads table). `discover alleles` and
`search exact` carry that number into their tables: for every row, the
mean and the median over the reads that show the sequence with these
surroundings (the reads counted in `full_count`).

The columns do not decide anything. They are there to compare: a
sequence whose reads were read clearly worse than the reads of the other
sequences deserves a second look, whether it is a known allele or a new
one.

**What to plot.** The distribution of `expected_errors_median` over all
rows of the table, for example as a histogram, with the sequences that
are not in the database (`_S` in `allele_name`) in another colour. Most
rows fall into one group; look at the rows to its right.

| allele_name | case | full_count | expected_errors_median | |
|---|---|---|---|---|
| IGHV1-69\*01 | D07 | 412 | 0.31 | the usual value of this donor |
| IGHV3-23\*01 | D07 | 388 | 0.29 | |
| IGHV1-69\*01_S1234 | D07 | 96 | 0.33 | read like the known alleles |
| IGHV3-23\*01_S5678 | D07 | 14 | 0.84 | read clearly worse: look closer |

Example values.

**How to compare.**

- **Within a donor.** A well that was sequenced poorly has higher values
  for all its sequences. Compare a row with the other rows of the same
  donor first, then with the same sequence in other donors.
- **Within a gene type and a run.** Longer reads have more bases and
  therefore more expected errors; values of V, D and J tables, or of
  runs with other read lengths, are not on one scale.
- **Median and mean.** The median is the typical read. A mean far above
  the median says that a few reads were read very poorly.

**What the number can and cannot show.**

- It is the quality of the whole read, not of the base where a sequence
  differs from the database. A single wrong base of good quality does not
  move it.
- In reads merged from pairs it is sharper: a base on which the two reads
  of a pair disagreed gets a low quality, which adds between 0.1 and 0.5
  expected errors to that read. A sequence that exists only because of
  such disagreements stands out.
- A real allele can have a high value (a poor well, a long amplicon), and
  an artifact of PCR, which is copied faithfully by the sequencer, has an
  ordinary one. Read the columns together with the
  [evidence columns](evidence.md), not instead of them.

To leave poor reads out before counting, see `--max-expected-errors` of
[`preprocess demultiplex`](commands.md#preprocess-demultiplex).

### Other files written

| File | Content |
|---|---|
| `<output>.flank-split.tsv.gz` | Written only when needed: alleles with enough reads in total (`count`) whose reads are spread over several surroundings, none of which passes on its own. They are missing from the main table; this file tells you so. Lowering `--min-full-count` and `--min-full-ratio` reports them. |
| `<output>.unfiltered.tsv.gz` | With `--write-unfiltered`: all sequences before the thresholds. |
| `<output>.absorbed.tsv.gz` | With `--absorb-errors`: every group of reads that was counted with a sequence one difference away, with the donor, the sequence it went to (`sequence`, `sequence_with_flanks`, `exact_reads`), the reads (`read_sequence`, `reads`), the difference (`change`: `A>G`, `-A` for a base the reads lack, `+A` for one they have in addition) and its place (`position` in the sequence, empty when it lies in the flanks; `position_with_flanks`). |
| `immunediscover.log` | Every run: the command, the settings in effect, every message and how the run ended, appended in the folder the command was run from ([the log](commands.md#the-log-of-what-was-run)). |

## From the table to a list of new alleles

```
# the sequences that are not in the database, one FASTA record per sequence
immunediscover table to-fasta novel.tsv.gz novel.fasta \
    --not-in IGHV.fasta --min-cases 2
```

`--min-cases 2` keeps sequences found in at least two donors. Before
exporting, sort the table by `allele_name` and look at `copies`,
`evidence`, `db_distance`, `donors_seen` and `segregates` for each candidate.

Where the candidates lie in the genome is found with
[`search genome`](commands.md#search-genome): it writes the chromosome,
the position and the differences of the nearest place beside each, and
can keep only those on the expected chromosome.

## Troubleshooting

**A known allele of my donor is missing.** Look in
`<output>.flank-split.tsv.gz`, then run with `--write-unfiltered` and search for it in
the unfiltered table: its `count`, `ratio` and `db_distance` show which
threshold removed it.

**Too many new alleles.** Raise `-c` and `-r`, give `--pseudogenes`, and use
the evidence columns: sequences with evidence 0, with `segregates` false,
or many differences from the database are the first to review.

**Nothing is found with a database from another species.** No read
contains a database allele exactly, so no surroundings are learned. Set
`--flank-max-distance` to a few differences.

**The second run is not faster / uses old results.** The cache is in
`--work-dir`. It is reused only when reads, database and surroundings
settings are unchanged; `--ignore-cache` forces a new search. The
learned surroundings are stored, and with `--assign-with blast` the BLAST
results; the built-in aligner assigns the reads again in every run.

**"blastn: the program was not found".** BLAST is used only with
`--assign-with blast`. Leave the option out, or install BLAST+ (see
[Installing](install.md#what-else-is-needed)).

**"Another discover alleles run is working on the same reads and
database".** Every combination of reads, database and pseudogenes has its
own folder of intermediate files, and one run uses it at a time. Runs on
other reads or with another database (V, D and J on the same plate, for
example) can go on side by side. For two runs on the same reads and
database, wait for the first or give the second another `--work-dir`. If
the message appears although no run is active, delete the `lock` file it
names.
