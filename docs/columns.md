# Columns of the result tables

Four commands report sequences per donor: `search exact`,
`search heptamer`, `discover alleles` and `discover dgenes`. Their tables
are built the same way. A column that appears in several of them has the
same name, the same meaning and is computed by the same code, so what you
learn about a column in one table holds in the others.

Every table has its columns in this order:

1. [Identity](#identity): what the row is.
2. [Counts](#counts): how many reads support it.
3. The columns only this command can give (described with the command).
4. [The plate](#the-plate): the sequence among the other sequences and
   donors. In `search exact`, whether the donor may hold
   [reads of another well](#possible-spill-over) follows here.
5. [Evidence](#evidence): how many copies, in how many donors, how likely
   an artifact.
6. [Read quality](#read-quality): how well its reads were read.

## Which table has what

| | `search exact` | `search heptamer` | `discover alleles` | `discover dgenes` |
|---|---|---|---|---|
| Identity | yes | yes | yes | yes |
| `nearest_allele`, `db_distance`, `db_differences`, `named_after_differences` | no: every row is a database allele | yes | yes | yes |
| `count`, `ratio` | yes | yes | yes | yes |
| `full_count`, `full_ratio`, `flank_index` | yes | yes | yes | no: no versions of surroundings |
| The plate | yes | yes | yes | yes |
| [Possible spill-over](#possible-spill-over) | yes | no | no | no |
| `copies`, `donors_seen`, `carriers`, `segregates` | yes | yes | yes | yes |
| `evidence`, `relation`, `usual_parent_ratio` | no | no | yes | yes |
| Read quality | yes | yes | yes | yes |

`search exact` and `search heptamer` follow the alleles of the database:
they do not see the sequences that sequencing and PCR errors produce
around them. Without those, the share of artifacts on the plate cannot be
learned, so the three columns that rest on it are left to the two
`discover` commands.

## Identity

| Column | Meaning |
|---|---|
| `well` | Well of the plate: the row number of the donor in the index sheet. |
| `donor` | Donor identifier, as given in the index sheet. |
| `gene` | Gene of the sequence: the part of the name of `nearest_allele` before `*`. |
| `allele_name` | Name of the sequence. The name of the database allele if the sequence is one; otherwise the name of the nearest allele followed by `_S` and four digits worked out from the bases of the sequence (`IGHV1-69*01_S1234`). The same sequence has the same name in every donor and command of a run, and in other runs unless another sequence named after the same allele draws the same digits ([names across runs](discover-alleles.md#names-across-runs)): across runs, `sequence` identifies an allele, the name labels it. |
| `nearest_allele` | The database allele the sequence is nearest to: the one with the fewest substituted, inserted and deleted bases beside it. Of several alleles that are equally near, the one that stands first in the FASTA file: the order of the file decides such a tie, and with it the name of a new sequence. In `discover alleles`, where the reads show that a new sequence lies in another gene, the nearest allele of that gene ([how](discover-alleles.md#the-gene-of-a-new-sequence)). Equal to `allele_name` for a database allele. |
| `sequence` | The sequence itself, allele-sized, without what surrounds it in the reads. This is what to export as an allele. |
| `db_distance` | Differences between `sequence` and `nearest_allele`: substituted, inserted and deleted bases. 0 means that nothing in the database speaks against the sequence being that allele: it is the allele (`allele_name` and `nearest_allele` are the same), or the allele has an `N` in the database, a base that was not read, and the sequence agrees with it everywhere else. Such a sequence has a name of its own, for the database does not say that it is the allele, and `discover alleles` names it in a warning. |
| `db_differences` | Where `sequence` differs from `nearest_allele`, by position in that allele, counted from its first base: the bases `db_distance` counts, each with its place. Written as variants are written in the literature and separated by `;`: `152C>T` (the C at position 152 is a T), `160delA` and `160_162delACG` (bases missing), `152_153insGG` (bases added between two positions; `0_1ins` before the first base). Bases added or lost in one piece are one entry, also where a base that agrees could stand between two parts of them; in a repeat, where they could lie at several places, the first place is given. Empty for a sequence that is in the database. |
| `named_after_differences` | Filled when `nearest_allele` is itself an allele that was found (`IGHV1-2*02_S1234`) and the allele it is named after (`IGHV1-2*02`) is in the FASTA file too: where `sequence` differs from that allele, written as in `db_differences`. It says how far the sequence is from the allele of the original database, which `db_differences` does not when the nearest allele is a found one. Empty otherwise. |

A row is one sequence in one donor. Where the bases next to the sequence
are part of the result (the recombination signal, the heptamer, the
surroundings learned by `discover alleles`), a sequence can have several
rows in a donor, one per version of those bases; see `flank_index`.

### A donor in two wells

The index sheet may name the same donor for two wells. The
tables keep the two apart: a row belongs to one well, the one in `well`,
and "the donor" of a row is that well of the donor.

- **What is measured is measured in the well.** `count`, `ratio`,
  `full_count`, `full_ratio`, the columns of [the plate](#the-plate),
  `copies`, `evidence`, `relation` and the read quality are those of
  the well of the row. Two wells of a donor are two measurements.
- **Where donors are counted, a donor is a name in `donor`.** Two wells of one
  donor are one donor in `donors_seen`, `carriers` and `segregates`, in
  the donors that [`analyze chimera`](commands.md#analyze-chimera)
  counts, and in [`analyze haplotypes`](commands.md#analyze-haplotypes).
  A sequence that only the two wells of one donor hold is seen in one
  donor. [`analyze genotype`](commands.md#analyze-genotype) gives a
  donor the reads of both its wells.
- **Reads that pass between wells are a matter of wells.** The columns
  of [possible spill-over](#possible-spill-over) are worked out for
  every well by itself, and say so [below](#possible-spill-over).

## Counts

| Column | Meaning |
|---|---|
| `count` | Reads of the donor that show the sequence, whatever is next to it. |
| `ratio` | `count` divided by the `count` of the sequence of the same gene with the most reads in the donor. 1 for that sequence itself; about 1 for the second allele of a heterozygous donor; small for errors. In `discover dgenes`, a sequence more than three bases from every known allele is [of a gene of its own](commands.md#the-gene-a-found-sequence-is-held-against). |
| `full_count` | Reads that show the sequence with the neighbouring bases of this row. In `search exact` and `discover alleles` a read in which one of these bases was read differently is a read of the row it differs from, and counts there; a read in which some of them were not read (`N`) counts with the row it agrees with, in `search heptamer` too (see below). These reads are a part of `count`. |
| `full_ratio` | `full_count` divided by the largest `full_count` of the same gene in the donor. |
| `flank_index` | Rank of this version of the neighbouring bases among the versions of the sequence in the donor: 1 has the most reads. |

`count` and `ratio` repeat on every row of a sequence in a donor;
`full_count` and `full_ratio` belong to the row.

A sequencing error beside a sequence makes no version of its own. With
40 bases beside a sequence and one wrong base in a hundred, a third of
its reads have such an error, each at another place. Counted apart they
would be rows of one read, and a sequence with reads enough could fail
`--min-full-count` for no other reason than errors beside it. So a
version that differs from a more abundant version of the same sequence
in the same donor in one base, and that is a single read or at most one
in a hundred of the reads of that version, is counted with it. In
`discover alleles` the base may be another, missing or added; in
`search exact`, which reports a fixed number of bases, it is another
base. The commands say how many reads were counted this way. Two reads
or more that agree on another base beside the sequence (above one in a
hundred) are a second surrounding and keep their row, and so does a read
that differs in two bases. `count` is the same with and without this
rule: only the row a read is counted in changes.

A base that was not read makes no version either. Where the sequencer
could not read a base it writes `N`, and when a cycle fails it does so
at the same place in many reads of a run. Such reads agree with a
version at every base they were read at; counted apart they would be a
row with an `N` beside the sequence, and the version would be short of
them. So a version that holds a letter other than A, C, G and T, and
that has the bases of a version without such letters wherever it was
read, is counted with that version, however many its reads are (with
the most abundant, if it fits several). This holds in `search exact`,
`discover alleles` and for the heptamer of `search heptamer`; the
commands say how many reads were counted this way. A version that fits
no version read at every base keeps its row. An `N` is no base read
differently either: a version that differs from a more abundant one
only where that one holds an `N` is not counted with it.

The thresholds on these columns have the same names in every command:

| Option | Column | Meaning |
|---|---|---|
| `-c`, `--min-count` | `count` | Fewest reads of a sequence in a donor. |
| `-r`, `--min-ratio` | `ratio` | Smallest share of the best sequence of the gene in the donor. |
| `--min-full-count` | `full_count` | Fewest reads of one version of the neighbouring bases. Cannot be larger than `--min-count`. Unless given, the value of `--min-count`. |
| `--min-full-ratio` | `full_ratio` | Smallest share for one version. Unless given, the value of `--min-ratio`. |

The defaults differ between commands and gene types, because D genes are
short and need more care than V genes; the help of each command shows
them, and `discover alleles --show-presets` lists those of `-g`.

## The plate

Computed over the rows of the table, that is, over the sequences that
are reported. In `search exact`, which filters on these columns, the
filters are applied until every row that is left passes them, so the
columns are always those of the rows in the table.

| Column | Meaning |
|---|---|
| `gene_count` | Reads of the gene in this donor: `count` summed over its sequences. |
| `donor_count` | Reads of all genes in this donor: `count` summed over its sequences in the table. With `--gene-prefix` of `search exact`, only the genes whose name starts with that text are summed: the reads of control genes are not counted among the reads of a donor. |
| `allele_share_of_gene` | `count` divided by `gene_count`: the share of the gene's reads in this donor that belong to this sequence. About 0.5 for each allele of a heterozygous donor, 1 for a homozygous one. |
| `allele_share_of_donor` | `count` divided by `donor_count`: the reads of the sequence as a share of all the donor's reads. For a control gene, its reads beside the donor's reads, which it is not a part of. Empty when `donor_count` is 0: a donor in which only control genes were found. |
| `gene_share_of_donor` | `gene_count` divided by `donor_count`: the reads of the gene as a share of all the donor's reads. A gene far below its usual share may be deleted on one chromosome. For a control gene and for a donor with a `donor_count` of 0 as in `allele_share_of_donor`. |
| `cross_donor_median_count` | What is usual on the plate for a sequence of this gene: the median `count` over every sequence of the gene in every donor. |
| `cross_donor_median_allele_count` | The median `count` of this sequence in the donors that have it. |
| `cross_donor_median_gene_count` | What is usual on the plate for the gene: the median `gene_count` over the donors that have the gene, each donor once, however many of its alleles the donor has. |
| `donor_to_cross_donor_median_ratio` | `donor_count` divided by its median over the donors with such reads, each donor once: how many reads this donor has beside what is usual on the plate. Far below 1 is a well that is all but empty. |
| `allele_to_cross_donor_median_ratio` | `allele_share_of_donor` divided by its median over the donors that have the sequence: the share of this donor's reads that show the sequence beside the share that is usual for it. Shares and not reads, so a donor with few reads has it near 1 like the others. Far below 1 suggests reads carried over from another well. Empty where the share is. |
| `gene_to_cross_donor_median_ratio` | `gene_share_of_donor` divided by its median over the donors that have the gene, each donor once: the share of this donor's reads that are of the gene beside the share that is usual for it. About 0.5 is what a donor shows that lacks the gene on one chromosome. Empty where the share is. |

**The donors that have it.** What is usual for a gene or a sequence is
asked of the donors that have it, not of those that show a few stray
reads of it: reads that were given to the wrong well, or reads of a like
gene with one base read wrong. A donor counts as having it whose share is
at least an eighth of the third highest share on the plate, in a well that
has a sample: one with at least a twentieth of the reads of the well with
the third most. Strays are few all together, too. So where the donors
below that line together have more than a quarter of the gene, or the
wells below it more than a tenth of all reads, the line is drawn
lower: three wells with twenty times the reads of the others do not make
the others empty. The medians of this table are taken over these donors.
Every row still has its ratio to them, so a donor with strays shows a
ratio far below 1. On a plate where most donors lack a gene, or where most
wells are empty, a median over all reads would be that of the strays. A
sequence that only one or two donors have cannot be told from strays in
this way: `donors_seen` and `carriers` say more there.

Because these columns are computed over the reported rows, `gene_count`
of `discover alleles` (which also reports sequences outside the database)
can be larger than that of `search exact` for the same donor.

## Possible spill-over

Added by [`search exact`](commands.md#possible-spill-over). They say
whether a well may hold reads of another well: what it shows of the
alleles of that well, which of them it has in few reads and which not at
all, is far likelier with reads of that well than without. Unlike the
columns above, they are worked out from every allele found in the reads,
also those that the thresholds keep out of the table.

The columns are those of a well. With every donor in one well, as on
most plates, that is the donor, and the columns are named after it.
[A donor in two wells](#what-the-columns-say-of-a-donor-in-two-wells)
has them for each well by itself.

| Column | Meaning |
|---|---|
| `allele_few_reads` | `true` when the allele is one of the alleles with few reads of the well: at least three reads, and less than half the reads of the allele of the same gene with the most reads in the well. |
| `donor_alleles_few_reads` | How many alleles with few reads the well has, those that are not in the table included. The same in every row of the well. |
| `donor_spill_log10_ratio` | How many times likelier it is to find what the well shows when some of its reads came from one other well than when none did, for the likeliest other well, as a power of ten: 6 stands for a million times, 0 for as likely, and below 0 no other well explains it better than none. The same in every row of the well, also of one that is not marked. Empty when no other well carries an allele that could show in few reads here. |
| `donor_possible_spill` | `true` in every row of a well that may hold reads of another well: `donor_spill_log10_ratio` is 4 or more (10,000 times); on a plate of more than 100 wells it takes as many times as there are pairs of wells, 5.2 for 384 wells. |
| `donor_spill_from` | For a well with `donor_possible_spill`: the donors whose wells the reads may come from, the likeliest first, separated by `;`. A second one is named when it is as far likelier once the reads of the first are known. A donor that sits in more than one well is written with the well: `D07 (well 31)`. Empty for a well that is not marked. |
| `donor_spill_alleles` | For each donor of `donor_spill_from`, in the same order and separated by `;`: how many of the alleles with few reads its well carries as main alleles, those not counted that a donor named before it carries. |
| `spill_from` | In the row of an allele with few reads of a marked well: the first donor of `donor_spill_from` whose well carries it as a main allele, written in the same way. Empty when none does. |
| `spill_from_count` | The reads of the allele in the well named in `spill_from`. |

### What the columns say of a donor in two wells

Reads pass from one well to another, not from one donor to another, so
every well is looked at by itself.

- The rows of a well say what holds for that well. One well of a donor
  can be marked and the other not: reads of another well in the first
  say nothing of the second. To know whether a donor is touched at all,
  look at `donor_possible_spill` in the rows of each of its wells.
- The two wells of a donor hold the same alleles, so one cannot have
  given reads to the other in a way that shows. An allele that the
  donor carries as a main allele in its other well is its own in this
  one too, however few reads it has here: it is not an allele with few
  reads (`allele_few_reads` is `false`), and a well of the same donor
  is never named in `donor_spill_from` or `spill_from`.
- Where another donor is named that sits in two wells, the well is
  written with the name, `D07 (well 31)`, so that it is clear which of
  them the reads may have come from.

## Evidence

| Column | Meaning |
|---|---|
| `copies` | How many copies of the sequence the donor holds: its reads divided by the reads that one copy of the gene gives in this well. That unit is worked out from the whole plate, as the DNA in the well (one number per well) times how well the gene amplifies (one number per gene), fitted to the reads of the alleles of the gene: its database alleles, and the sequences outside the database that donors carry in their place. Whether a gene has more than two copies is judged on its database alleles alone, and only where more than half of the donors holding it, and at least five, show more. Where most donors holding the gene hold it once, because many chromosomes lack it, the unit is one copy if the donors show that clearly. About 1 for an allele on one chromosome, about 2 on both, far below 1 for artifacts, above 2 for a sequence in more than two places of the genome. Empty where the plate cannot say what one copy gives in the well: fewer than three genes with reads in the well (in a run with reads of one or two genes, in every row), fewer than three donors with reads of the gene, or fewer than 5 reads expected for one copy. |
| `evidence` | How unlikely it is that the sequence is an artifact, as a power of ten: 2 means about one in a hundred sequences like it is one, 0 that artifacts are as common as real sequences at this amount. It is found by counting. First, how much of the sequence errors of single reads of the more abundant sequences beside it explain, at the rate at which such errors occur on the plate for each `relation`. Then, for the rest, the artifacts of the plate are counted below a fifth of a copy, where nearly everything is one; how fast they thin out with more copies is continued upwards; and the number expected around the `copies` of this sequence is divided by the number of sequences seen there. Never above 9. Empty when one copy of the gene would give fewer than 20 reads in the donor. |
| `relation` | What the sequence could be an artifact of in this donor. It is held against the sequences of the same gene with more reads there, up to the eight with the most: `1 difference`, `2 differences`, `3 differences` or `4+ differences` from the nearest of them; `join of two` when it begins as one of them and ends as another, whatever their lengths; `top of gene` when none has more reads. |
| `donors_seen` | Donors of the plate in which the sequence was seen at all, even in a single read and below the thresholds. A donor in two wells is one donor. |
| `carriers` | Donors holding at least a quarter of a copy of the sequence (`copies` of 0.25 or more) in a well. A donor in two wells is one donor. A donor whose wells have no `copies` (too few reads) is not counted. |
| `segregates` | `true` when some donors carry the sequence and others do not, as alleles do. `false` when 90 % or more of the donors carry it, or when it follows the more abundant sequence it resembles: 90 % or more of the other donors with that sequence show it at the same share of it as here (at least three such donors), and 90 % or more of the other donors that carry it hold that sequence too. The donors of the 90 % are those that `carriers` can count: the ones with `copies` in a well. Empty when there are fewer than 10 of them, for both rules. |
| `usual_parent_ratio` | For a sequence that most donors show: its reads divided by the reads of the more abundant sequence it resembles, the highest such share that more than half of the other donors with 20 reads of that sequence reach (0.01 is 1 %). A low, steady share in every donor is what an error that recurs looks like. Empty when no more than half of those donors show the sequence, or fewer than three of them have 20 reads of the sequence it resembles. |

[Evidence columns](evidence.md) explains how they are computed and how to
read them together. They are learned from everything a run saw, before
the thresholds, and they do not remove anything.

## Read quality

| Column | Meaning |
|---|---|
| `expected_errors_mean`, `expected_errors_median` | Mean and median of the expected number of errors of the reads that show the sequence with exactly the neighbouring bases of the row: the reads of `full_count`, without those counted with the row for one base read differently (in `discover dgenes`, which has no `full_count`, the reads of `count`). The expected number of errors of a read is the sum, over its bases, of the probability that the base is wrong, which the sequencer gives as the quality of the base: 450 bases of quality 30 make 0.45. Empty when the reads table has no column `expected_errors`. |

These columns are carried along from the reads: `preprocess demultiplex`
writes the [expected errors](merge-pairs.md#expected-errors-of-a-read) of
every read, and each command summarises them for the reads behind a row.
[How well a sequence was read](discover-alleles.md#how-well-a-sequence-was-read)
says how to use them.

## Chimeras

Added by [`analyze chimera`](commands.md#analyze-chimera) to the table
it is given. All but `chimera_in_donor` are the same in every row of a
sequence. A chimera is made in a well, so the two sequences it could be
joined from are looked for in the well, and reads are compared there;
donors are counted by `donor`, a donor in two wells once.

| Column | Meaning |
|---|---|
| `chimera` | Whether the sequence is a chimera, made while the DNA was amplified: `yes`, `no` or `unclear`. One answer for the sequence, from all donors of the plate. `yes` needs four things: in its donors the sequence begins as one sequence with more reads and ends as another; no donor has it without those two, but for a few reads that can have come from another well; it has a small share of their reads; and its bases make a chimera more likely than a copying error, which, with the mutation rates of CHMMera, they never do for a sequence that is a single base from one of the two. |
| `chimera_reason` | A sentence that says what the answer in `chimera` rests on: which of the questions decided it, with the numbers. |
| `chimera_in_donor` | The same question for the well of this row alone: `yes` when two sequences with more reads that it could be joined from are there, it has a small share of their reads and its bases say chimera (with the mutation rates of CHMMera, never for a sequence a single base from one of the two); `no` when the two are not there, or when it has as many reads as they have; `unclear` otherwise. A sequence that exists on its own can still be a chimera in some donors. |
| `chimera_start`, `chimera_end` | The sequence it starts like and the sequence it ends like: the two it could be joined from, by name. Empty for a sequence that is never such a join. |
| `chimera_overlap` | How many bases of the sequence could come from either of the two, `chimera_start` or `chimera_end`: the stretch where the part that is like the first and the part that is like the second overlap. Somewhere in it the copying changed from the one to the other. |
| `chimera_overlap_first`, `chimera_overlap_last` | The first and the last base of the stretch that `chimera_overlap` counts, by position from the first base of `sequence`. Before the first, the sequence is like `chimera_start` alone; after the last, like `chimera_end` alone. When the two parts only touch, the first is one more than the last: the join lies between these two bases. |
| `chimera_start_differences`, `chimera_end_differences` | Where `sequence` differs from the sequence named in `chimera_start` and from the one named in `chimera_end`, by position in each, written as in `db_differences`. A chimera differs from the one it starts like only after the stretch, and from the one it ends like only before it. |
| `chimera_donors` | Donors that have the sequence together with two sequences it could be joined from, both with more reads, in every well in which they have it. A donor is counted once, however many rows or wells it has the sequence in. |
| `chimera_other_donors` | Donors that have the sequence in a well without two such sequences. The sequence then exists on its own, unless all of these donors have at most a tenth of the reads another well has of it, which can have come from there: `chimera_reason` says how many of them do. |
| `chimera_parent_ratio` | The reads of the sequence divided by the reads of whichever of `chimera_start` and `chimera_end` has fewer in the well: the median over the donors of `chimera_donors`. For a donor in two wells, the well with the most reads of the sequence is taken. Small for a chimera, about 1 for an allele. |
| `chimera_probability` | The probability, from its bases alone, that it is a chimera of sequences with more reads in its well (0 to 1), by the model of CHMMera: the median over the donors of `chimera_donors`, taken as for `chimera_parent_ratio`. High when it has several bases of each of two sequences; low when it is one or two bases from a single sequence, which an error of copying explains as well. |
| `chimera_error_rate` | Only with `--error-rate-from-plate`: the share of the bases that a copy has wrong, measured on the plate from the sequences that differ at one base from a sequence with more reads in the same well and could not be two of its sequences joined, allowing for the fewest reads and the smallest share of its gene with which the table reports a sequence. The model takes it as its mutation rate. The same in every row; empty when the plate has too few such sequences to measure it. |

## The wells of a sequence

Added by [`analyze chimera`](commands.md#analyze-chimera) when it is
given the index sheet with `--indices`. They say whether the reads of a
row could have come [from another well](commands.md#reads-from-other-wells).
A well is written as its number: the row of the index sheet, from 1.

| Column | Meaning |
|---|---|
| `plate_wells` | Wells of the table that have this sequence, the well of the row included. |
| `plate_wells_with_more` | How many of the wells of `plate_wells` have at least ten times the reads of the sequence in the well of this row. The reads of a sequence in a well are its `count`, taken once, however many rows the well has for it. With 0 the reads of the row came from no other well, and the next two columns are empty. |
| `plate_reads_could_come_from` | Among the wells with at least ten times the reads, those that are tied to the well of the row, each with what ties it: `forward` for the same forward index, `reverse` for the same reverse index, `beside` for a place next to it on the plate. `31:reverse;44:forward+beside` names well 31, which has the same reverse index, and well 44, which has the same forward index and lies beside. The well with most reads comes first. Empty when no such well is tied to it. |
| `plate_nearest_well_with_more` | Written when wells have ten times the reads but none is tied to the well of the row: the one whose two indices are most like its own, as `well:forward:reverse`, with the bases in which the forward and the reverse indices of the two wells differ. `31:4:6` is well 31, with 4 bases between the forward and 6 between the reverse indices. Empty when the indices of the wells cannot be compared base by base (different lengths, or an index that is a pattern). |

## Place in the genome

Added by [`search genome`](commands.md#search-genome) to the table it is
given. Empty for a sequence that has no place near enough in what was
read of the genome.

| Column | Meaning |
|---|---|
| `genome` | The genome that was searched: the assembly for a genome named to the command (`GRCh38.p14 (hg38)`), or the file for a genome of your own. |
| `genome_chromosome` | The chromosome of the nearest place of the sequence in the genome, which is the place where the smallest share of the bases that were read differs: `14`, `15`, `X`. |
| `genome_record` | The record of the genome the place is on: the chromosome itself (`chr14`), or an alternate haplotype or a patch under its own name. |
| `genome_start`, `genome_end` | First and last base of the place on that record, counted from 1. |
| `genome_strand` | `+` if the sequence lies on the record as written, `-` if its reverse complement does. |
| `genome_distance` | Bases that differ between the sequence and the genome at the place. 0 means the genome holds the sequence unchanged, apart from the bases that were not read (`genome_unread`). |
| `genome_unread` | Bases of the place of which nothing can be said, because the sequence or the genome has an N there: neither equal nor different. Where there are any, `genome_distance` could be higher, had they been read. |
| `genome_cigar` | The alignment along the genome: `=` equal, `X` different, `M` a pair with an N in the sequence or in the genome, `I` base only in the sequence, `D` base only in the genome. |
| `genome_sequence` | The bases of the genome at the place, written in the orientation of the sequence. |
| `genome_other_chromosome`, `genome_other_position` | The nearest place on any other chromosome than `genome_chromosome`, which says how sure the place is: the chromosome, and the record with the first base of the place. |
| `genome_other_distance` | Bases that differ between the sequence and the genome at the place of `genome_other_position`. The more there are beside `genome_distance`, the surer the first place; equal when the genome holds the sequence in both. |
| `genome_other_unread` | Bases at the place of `genome_other_position` of which nothing can be said, as in `genome_unread`. |

## Using the tables in other commands

Because the names are shared, the tables of all four commands go into
the same commands without naming columns:

```
immunediscover analyze genotype exact.tsv.gz genotypes.tsv
immunediscover analyze haplotypes novel.tsv.gz haplotypes.tsv
immunediscover table to-fasta novel.tsv.gz novel.fasta --not-in IGHV.fasta
immunediscover search genome novel.tsv.gz located.tsv grch38
```

`allele_name` and `sequence` are the defaults of `--allele-column`,
`--name-column` and `--sequence-column`.

## Names of earlier versions

Up to 0.17.0 the tables called the donor `case` in some columns and
`donor` in others. Since 0.18.0 it is `donor` everywhere, in the tables
the program writes and in those it reads, the index sheet included:

| Up to 0.17.0 | Since 0.18.0 |
|---|---|
| `case` | `donor` |
| `case_count` | `donor_count` |
| `allele_share_of_case` | `allele_share_of_donor` |
| `gene_share_of_case` | `gene_share_of_donor` |
| `cross_case_median_count` | `cross_donor_median_count` |
| `cross_case_median_allele_count` | `cross_donor_median_allele_count` |
| `cross_case_median_gene_count` | `cross_donor_median_gene_count` |
| `allele_to_cross_case_median_ratio` | `allele_to_cross_donor_median_ratio` |
| `gene_to_cross_case_median_ratio` | `gene_to_cross_donor_median_ratio` |
| `case_to_cross_case_median_ratio` | `donor_to_cross_donor_median_ratio` |
| `other_case` | `other_donor` |

The options named after them, and one other, were renamed with them:

| Up to 0.17.0 | Since 0.18.0 |
|---|---|
| `--case-column` | `--donor-column` |
| `--case-pattern` | `--donor-pattern` |
| `--min-cases` | `--min-donors` |
| `--min-case-median-ratio` | `--min-donor-median-ratio` |
| `--workdir` | `--work-dir` |

A table of an earlier version is not read as if it had the new names.
Where a command needs one of these columns and the table has it under
its old name, the command stops and says so: make the table again with
this version, or rename the column in the first line of the file. The
web app does not read such a table either, and says the same. An option
of an earlier version is refused with its new name. What `discover
alleles` keeps in its work folder, and the record of a run beside its
results, are made anew by this version: neither is used by a program
built from other sources.
