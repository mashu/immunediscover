# Merging read pairs

A paired-end run reads every DNA fragment twice: once from each end. The
sequencer writes two files, usually named `..._R1_...fastq.gz` and
`..._R2_...fastq.gz`, with the two reads of each fragment at the same
position in both files.

All other commands expect **one read per fragment**. `preprocess
merge-pairs` makes that read: where the two reads of a pair overlap, they
are joined into one read that covers the whole fragment.

```
fragment   ─────────────────────────────────────────────
read 1     ──────────────────────────▶
read 2                    ◀──────────────────────────
                          └─ overlap ─┘
merged     ─────────────────────────────────────────────
```

If your run is single-end (one file per plate), skip this step and go on
with [`preprocess demultiplex`](commands.md#preprocess-demultiplex).

## Running it

```
immunediscover preprocess merge-pairs plate_R1.fastq.gz plate_R2.fastq.gz plate.fastq.gz
```

The ending of the output name decides what is written:

| Ending | What is written |
|---|---|
| `.fastq` or `.fq` | The merged reads with their qualities. |
| `.fasta`, `.fa` or `.fna` | The sequences alone, without qualities. |
| any of these followed by `.gz` | The same, compressed. |

`preprocess demultiplex` reads either. Keep the qualities (`.fastq`) if
you may want to look at them later; the commands of this program do not
use them after merging.

The two files must hold the same pairs in the same order. Two reads
are taken as the reads of one pair by their names up to the first
space: the names are the same, or they are the same up to a read
number at their end, 1 in the first file and 2 (or 3) in the second,
after a character that is neither a letter nor a digit (`read7/1` and
`read7/2`, `read7.1` and `read7.2`). A number anywhere else is part of
the name: `sample1_read5` and `sample2_read5` are reads of two samples,
and the command stops with the names of both.

Merged reads keep the name of the pair up to the first space and are
written in the order of the input. They run in the direction of the
first read, so the order of the two files matters: with R1 and R2
swapped, every merged read is turned around, and `preprocess demultiplex`
finds the indices at the wrong ends (it says so).

## What happens to each pair

1. **The unread end is cut off.** Towards the end of a read the
   sequencer is less and less sure. Bases it could not read at all get
   quality 2. A run of at least five such bases at the end of a read is
   cut off (`--tail-quality`, `--min-tail`). If less than 64 bases are
   left, the pair is left out (`--min-length`).
2. **The second read is turned around**, so that both reads run in the
   same direction.
3. **Every way of laying the reads is counted.** The two reads are laid
   on each other without gaps in every way there is: the second read
   starting at the first base of the first read, at its second base,
   and so on, and starting before it. For each way the places where
   they lie on each other are counted base by base: at how many both
   reads have read a base, and at how many of these the two bases
   differ. A base that a read has not read (N) is neither: it is no
   difference and no base the reads share
   ([unread bases](#unread-bases)). Nothing is passed over, so what is
   found does not depend on where the differences stand in an overlap.
4. **The overlap of the pair is chosen.** A way counts when the reads
   share at least 16 bases there (`--min-overlap`) and agree on at
   least 90 % of them (`--min-identity`). A second limit can be added:
   the number of bases at which they may differ (`--max-differences`),
   which has no limit unless you set one
   ([how much the two reads may differ](#how-much-the-two-reads-may-differ)).
   A pair with exactly one such way is merged there. A pair with none
   is left out: its reads are too uncertain, or they do not belong
   together. A pair with more than one is left out as well: its reads
   fit on each other in several ways, and nothing in them says which
   way is the fragment
   ([pairs that fit in more than one way](#pairs-that-fit-in-more-than-one-way)).
5. **The reads are joined.** Outside the overlap the merged read is the one
   read that covers the place. Inside the overlap every base was read
   twice:
    - if both reads show the same base, it is kept and its quality goes
      up: two independent readings agree;
    - if they differ, the base with the higher quality is kept (that
      of the first read when both are as sure) and its quality goes
      down;
    - if one read has not read the base (N), the base and the quality
      of the other read are kept; where neither has, the N stays, with
      the lower of the two qualities.

    The new quality is computed from the two qualities as described by
    Edgar and Flyvbjerg (2015); see [how qualities are
    combined](#how-qualities-are-combined).

Nothing is aligned with gaps and no base is invented: a merged read holds
only bases that at least one of the two reads shows.

## How much the two reads may differ

Two options limit the differences in the overlap.

- `--min-identity` is the share of the overlap on which the reads must
  agree. It is 0.9 unless you change it: `--min-identity 0.8` merges
  pairs that agree on 80 % of the overlap. The number of differing
  bases it allows grows with the overlap, which makes it the limit to
  use for most runs.
- `--max-differences` is the number of bases at which the reads may
  differ, whatever the length of the overlap. It has no limit unless
  you give one. With `--max-differences 12` a pair must keep both
  limits: agree on nine tenths of the overlap and differ at no more
  than 12 bases.

usearch has both limits at once, 0.9 and at most 5 differences. Five
differences are few for a long overlap. With reads of 300 bases on
fragments of 450 the reads overlap by 150 bases, the last and poorest
bases of both reads lie inside the overlap, and many pairs that agree
on nine tenths of it exceed five. That is why the number has no limit
here unless it is asked for. To set the limits that usearch sets, give
`--max-differences 5`.

Limits that two reads with nothing in common keep by chance are not
accepted ([limits that chance keeps](#limits-that-chance-keeps)): a
share below 0.69 with the shortest overlap of 16 bases, for example,
or a shortest overlap below 6 bases.

Merging a pair whose reads differ is safe to the degree that the
differences are settled. At every base where the reads differ, the base
of higher quality is kept. When one read is far surer than the other
(a base of quality 38 against one of quality 10), the kept base is
almost certainly right, and it gets a quality that says so. When both
are poor, or both are sure of different bases, the kept base is a
guess, and its low quality goes into the [expected
errors](#expected-errors-of-a-read) of the merged read. [The two reads
before they are merged](#the-two-reads-before-they-are-merged) shows
how often each happens in your run.

## Pairs that fit in more than one way

Some fragments repeat a part of themselves: a run of one base, a short
unit many times over (`ACACAC…`), or the same stretch twice. When both
reads of a pair end inside the repeats, the reads fit on each other in
more than one way, with one copy more or one copy less between them:

```
read 1     ─────────────ACACACACACACAC▶
read 2                  ACACACACACACAC─────────────     one way
read 2                    ACACACACACACAC─────────────   another, as good
```

Each way gives a merged read that both reads confirm at every base,
and each gives a read of another length. How many copies the fragment
holds cannot be read from such a pair: neither read reaches across the
repeats. A merged read of the wrong length is a sequence that is not in
the sample, and nothing marks it: it is written without one differing
base. Further on it would count as a read of an allele that has lost or
gained bases.

The same happens without a repeat of that kind when the last bases of
one read occur a second time in the fragment: the reads then fit where
they truly overlap, and a second time on those bases.

A pair is therefore merged only when exactly one overlap keeps the
limits (`--min-overlap`, `--min-identity` and, when it is given,
`--max-differences`). A pair with more than one is left out and counted
as "more than one overlap". The decision is made from the two reads of
the pair alone: it is the same for any number of threads and any order
of the pairs.

- Few pairs are concerned in most libraries: the reads must end inside
  the repeats, or share their last bases with another place of the
  fragment.
- If the reads of your library overlap by many bases, a higher
  `--min-overlap` takes the short ways out of the choice. With reads of
  300 bases on fragments of 450 the overlap is 150 bases, and
  `--min-overlap 100` merges a pair that also fits on its last 20
  bases. The option says that no pair of the library truly overlaps by
  fewer bases. A pair that does is left out as "overlap too short"
  or, if its reads also fit in a way that is long enough (both reads
  end in a run of copies), merged there, at a wrong length. So raise
  the limit only as far as the shortest overlap the fragments of your
  library can have.
- The wider the limits on the differences, the more ways keep them.
  With `--min-identity 0.7` more pairs have a second overlap than with
  0.9. The table `merged.fastq.gz.identities.tsv` says what each value
  merges, these pairs taken into account.

One kind of pair cannot be recognised. When the true overlap of a pair
is no choice (the reads do not reach each other, share fewer bases
than `--min-overlap`, or differ there by more than the limits allow)
and both reads end in the same repeat, they can fit in exactly one
other way that keeps the limits. The pair is then merged there, at a
length that is not that of its fragment. Such merged reads are rare.
Where the reads do not reach each other, or share only a few bases,
nothing in the pair can show them for what they are. Where they share
nearly as many bases as the limit asks (10 to 15 with the limit of 16),
a lower limit sees both ways and leaves the pair out as "more than one
overlap" (`--min-overlap 10`), at the price of merging other pairs on
overlaps that short.

## Unread bases

Where the sequencer could not tell a base, a read has N (or another
letter that is not A, C, G or T), as a rule with quality 2. Such a
place says nothing about the fragment:

- In a way of laying the reads, a place where either read has N is
  neither a difference nor a base the reads share. It does not count
  towards `--min-overlap`, and the share of `--min-identity` is that of
  the bases both reads have read: an overlap of 40 places with 5 N in
  one read is 35 shared bases, and the reads agree on all of them when
  their read bases agree.
- In the merged read the base and the quality of the other read are
  taken. Where both reads have N, the N stays, with the lower of the
  two qualities.
- The name of the merged read counts in `overlap` all places at which
  the two reads lay on each other, N or not, and in `differences` only
  bases that both reads have read
  ([what the name of a merged read says](#what-the-name-of-a-merged-read-says)).

## Limits that chance keeps

Two reads that have nothing in common still agree on about a quarter of
their bases, and on a few bases they often agree in full: on all of
four bases in one way of 256. As every way of laying a pair is looked
at, and there are two ways for every number of shared bases, limits
that are too wide would find an overlap in reads that have none, and
in reads that do overlap a second one beside it.

The command therefore works out, for the limits it is given, how often
two unrelated reads keep them somewhere (every way counted, with a
chance of one in four for two bases to agree), and refuses limits that
more than 1 pair in 1,000 of such reads keeps. The message names the
shortest overlap and the lowest share that would be accepted with the
other limits as they are:

```
error: --min-overlap 16 with --min-identity 0.6 would merge reads that do not overlap: two reads that have nothing in common keep these limits by chance in about 1 pair of 78, and limits are accepted when at most 1 such pair of 1000 keeps them. With --min-identity 0.6, give --min-overlap 26 or more; or with --min-overlap 16, give --min-identity 0.69 or more
```

| `--min-overlap` | Lowest `--min-identity` accepted |
|---|---|
| 6 or 8 | 0.88 |
| 10 | 0.81 |
| 12 | 0.76 |
| 16 | 0.69 |
| 20 | 0.64 |
| 30 | 0.57 |

With a shortest overlap below 6 bases no share is accepted. A number of
differing bases (`--max-differences`) narrows the limits too: with it a
lower share, or none, can be accepted (`--min-identity 0 --max-differences
2` is). With the limits that are accepted, a way that keeps them is an
overlap of the fragment and not a chance agreement, and the reasons for
the pairs that are left out say what is wrong with them: the reads of a
pair overlap "too short" or "differ too much" only where they agree
there on more than chance gives.

## Reading the report

At the end a chart says what became of the pairs:

```
What became of the read pairs (1,204,518 pairs)
  merged                  █████████████████████████████████████▌  1,101,377  91.4 %
  forward read too short                                              1,208  0.1 %
  no overlap found        █▍                                         41,062  3.4 %
  reads differ too much   ██                                         60,871  5.1 %

Merged reads: median length 452 bases; the two reads overlap by 148 bases (median) and agree at every base of the overlap in 71 % of the pairs

Length of the merged reads (bases); beside each: the mean overlap, the mean expected errors of a merged read, and the share of the pairs overlapping this way that were merged
  400-424  ▌                             9,114  overlap 188, 0.14 expected errors, 93 % merged
  425-449  ████████████████▍           301,871  overlap 163, 0.17 expected errors, 95 % merged
  450-474  ██████████████████████████  715,420  overlap 140, 0.21 expected errors, 95 % merged
  475-499  ████                         74,972  overlap 113, 0.30 expected errors, 96 % merged
```

Look at three things:

- **The share of merged pairs.** With a library made for the read length
  of the run, most pairs merge. The reasons for the rest are listed below.
- **The lengths of the merged reads.** They should be the lengths of your
  amplicons, indices included. A second group of much shorter reads is
  usually primer dimers or other short by-products; they are removed
  later by `--min-length` of `preprocess demultiplex`.

- **How sure the merged reads are along their lengths.** Beside every
  class of lengths stand the mean overlap of its pairs, the mean
  [expected errors](#expected-errors-of-a-read) of its merged reads,
  and how many of the pairs that overlap this way were merged. A base
  in the overlap was read twice: where the two reads agree it is surer
  than in either read, and where they differ the surer base is kept. As
  a rule a longer overlap, which gives a shorter merged read, therefore
  leaves fewer expected errors. With a short overlap the poor ends of
  the two reads cover only each other, and the bases before them were
  read once. The limits on differences are the same for every length,
  so a long overlap, with more bases at which two reads can differ,
  loses more of its pairs.

Small tables beside the merged reads hold these numbers, for a script or
for the [web app](web-app.md), which draws them:

- `merged.fastq.gz.pairs.tsv`: what became of the pairs. One row per
  outcome that occurred: `outcome` (`merged`, or the reason), `pairs`
  and their `share` of all pairs.
- `merged.fastq.gz.lengths.tsv`: the pairs that overlap, one row per
  length of the merged read.

| Column | Meaning |
|---|---|
| `merged_length` | Length of the merged read, in bases. |
| `merged` | Pairs that gave a merged read of this length. |
| `not_merged_for_differences` | Pairs whose reads overlap to give this length but differ too much, and were left out. |
| `overlap_mean` | Bases covered by both reads, as a mean over the merged pairs. |
| `differences_mean` | Bases of the overlap on which the two reads differ, as a mean over the merged pairs. |
| `without_differences` | Merged pairs whose reads agree at every base of the overlap. |
| `expected_errors_mean` | Mean expected errors of the merged reads. Empty where no pair was merged. |
| `expected_errors_at_most_1` | Merged reads with at most one expected error: they most likely hold none. |

- `merged.fastq.gz.qualities.tsv`: the qualities of the merged reads,
  base by base. One row per place in the read, up to the last base of
  the longest merged read.

| Column | Meaning |
|---|---|
| `position` | The place in the merged read, counted from 1. |
| `reads` | Merged reads that are long enough to have a base there. |
| `read_twice` | Of these, the reads in which the base lies in the overlap: it was read by both reads of the pair. |
| `quality_mean` | Mean quality of the base. |
| `quality_p10`, `quality_p25`, `quality_median`, `quality_p75`, `quality_p90` | The quality below which a tenth, a quarter, half, three quarters and nine tenths of the reads lie. |
| `error_probability` | Mean probability that the base is wrong. Times `reads` it is the number of wrong bases expected at this place. |

In the overlap most bases have the highest quality, because both reads
show the same base. The few bases at which the two reads differ get a
low quality, and they carry most of the expected errors of a merged
read: `error_probability` can therefore be higher inside the overlap
than outside it, while the median quality is higher there.

| Reason | What it means | What you can do |
|---|---|---|
| no overlap found | No way of laying the two reads keeps the limits, and in none do they agree on more than chance gives. The fragment is longer than the two reads together, the ends of the reads are too poor, or the two files do not belong together. | Check that R1 and R2 are from the same run. A library longer than the reads reach cannot be merged. |
| reads differ too much | The reads overlap on enough bases, but differ by more than the limits allow: on more than 10 % of the overlap unless `--min-identity` says otherwise, or at more bases than `--max-differences` when it is given. They still agree there on more than chance gives. With long overlaps (a 300-base read on each side of a fragment of 450 bases) the poor ends of both reads lie in the overlap. | Lower `--min-identity`, or leave out `--max-differences`; the run says what 0.9, 0.8 and 0.7 would merge. See [as many pairs as PEAR](#as-many-pairs-as-pear). Where the reads differ, the better base is kept. |
| forward / reverse read too short | After the unread end was cut off, less than 64 bases were left. | Usually a poor run or a poor cycle; little can be gained. |
| more than one overlap | The reads fit on each other in more than one way that keeps the limits, and each way gives a merged read of another length. The fragment repeats a part of itself where the reads end, or the last bases of one read occur twice in it. | Little for a single pair: which way is the fragment cannot be read from it. If the reads of the library overlap by many bases, a higher `--min-overlap` takes the short ways out of the choice. See [pairs that fit in more than one way](#pairs-that-fit-in-more-than-one-way). |
| overlap too short | The reads overlap within the limits on their differences, on fewer shared bases than `--min-overlap` asks for, and on more than chance gives. The fragments are nearly as long as the two reads together. | A lower `--min-overlap` merges them, as far down as the command accepts it. |
| read runs past the other | Only with `--discard-staggered`; see below. | |
| merged read too short / too long, base of low quality | Left out by `--min-merged-length`, `--max-merged-length` or `--min-quality`. | These limits are yours; without the options nothing is left out for them. |

If less than half of the pairs are merged, a warning names the most
frequent reason. If 5 % of the pairs or more overlap but differ too
much, the run says so, and says how many of all pairs a lower
`--min-identity` would merge, or the one that is set once
`--max-differences` is left out.

## The two reads before they are merged

Three more tables describe the two reads of the pairs that overlap,
before anything is decided about them: the merged pairs and those left
out for their differences alike. A pair that was left out for its
differences is counted at the overlap on which its reads agree best.
Pairs left out for any other reason are not in these tables: neither
those with more than one overlap, which have no one place at which to
count them, nor those left out by a limit on the merged read (its
length, or `--min-quality`). The tables answer the questions to ask when
few pairs merge, or before trusting the bases of the overlap. How long
are the overlaps? Which read is poor, and where? When the reads differ,
is one of them sure?

- `merged.fastq.gz.overlaps.tsv`: the pairs by the length of the
  overlap. `overlap` in bases, the pairs `merged` and those
  `not_merged_for_differences`. The overlap is the two read lengths less
  the length of the fragment: compare its median between runs to see
  whether a library fits its run as well as another.
- `merged.fastq.gz.identities.tsv`: for every share from 1.0 down to
  the lowest share that the command accepts with the shortest overlap
  of the run (0.69 with 16 bases; never below 0.5,
  [limits that chance keeps](#limits-that-chance-keeps)), in steps of
  0.01, the `pairs` that agree on at least that share of the bases of
  their overlap that both reads have read, merged or left out for
  their differences. Of these,
  `merged` are the pairs that this run merged. `would_merge` are the
  pairs, of all pairs of the run, that `--min-identity` merges with
  that value when `--max-differences` is not given and the other
  settings stay as they are; `share` is the share of `would_merge`
  among all pairs. It is worked out for every pair as a run with that
  value decides. A pair that agrees well enough is still left out when
  its merged read misses a limit on its length or `--min-quality`. And
  a lower value can leave out a pair that a higher one merges, when a
  second overlap of the pair keeps the lower limit as well
  ([pairs that fit in more than one way](#pairs-that-fit-in-more-than-one-way)).
- `merged.fastq.gz.settings.tsv`: the settings of the run, one row per
  option of the list at the end of this page: its name as `setting`
  and its `value`, empty for a limit that was not set. It says what the
  other tables were counted with.
- `merged.fastq.gz.two-reads.tsv`: the two reads base by base, each
  counted from its own first base. The sequencer reads one base after
  the other, and the later a base is read, the less sure it is. Base 1
  of the forward read is the first base of the fragment; base 1 of the
  reverse read is its last.

Every column but `read_position` exists twice, as `forward_…` and as
`reverse_…`:

| Column | Meaning |
|---|---|
| `read_position` | The place of the base in its read, counted from 1 in the order the bases were read. |
| `…_reads` | Reads that have a base of the fragment at this position. Fewer than at position 1 where short fragments end or the unread end of a read is cut off. |
| `…_quality_mean` | Mean quality of that base. Empty where no read has one. |
| `…_quality_p10`, `…_p25`, `…_median`, `…_p75`, `…_p90` | The quality below which a tenth, a quarter, half, three quarters and nine tenths of the reads lie. |
| `…_read_twice` | Of these reads, those whose base lies in the overlap: the other read shows a base of the same place. |
| `…_differing` | Of the reads in the overlap, those whose base differs from that of the other read. |
| `…_differing_kept` | Of the differing reads, those whose base is kept and is so much surer than the other that it gets a quality of 20 or more: it is wrong in fewer than 1 case in 100. |
| `…_differing_lost` | Of the differing reads, those whose base loses to such a base of the other read: this read made the error. The differing reads that are neither kept nor lost stay unsure. |
| `…_differing_quality_mean` | Mean quality of this read's base where the reads differ. |

Read them like this. `reverse_differing_lost` over `reverse_read_twice`
is how often the reverse read makes an error that the forward read
corrects, base by base; it usually rises towards the last bases of
the read.
`forward_differing_lost` says the same of the forward read. Where a
read loses nearly all its differences, the merged read loses little:
the other read was sure. Where many differences are neither kept nor
lost, both reads are poor, and the merged reads carry uncertain bases
there; `--max-expected-errors` of `preprocess demultiplex` leaves out
the reads that carry too many.

- `merged.fastq.gz.lowest-qualities.tsv`: for every quality from 0 to
  42, the `pairs` whose merged read has no base below it, and their
  `share` of all pairs. It is what `--min-quality` would merge with that
  value, the other settings as they are. A merged read is as sure as
  its least sure base only in this table: one base of the overlap on
  which the reads differ and that stays unsure, or one poor base that a
  single read covers, takes the read out. Use the table to see what a
  limit costs before setting one.

Two more tables show single pairs:

- `merged.fastq.gz.differences.tsv`: the pairs by the number of bases
  of the overlap on which their two reads differ. `differences`, the
  pairs `merged` and those `not_merged_for_differences`.
- `merged.fastq.gz.sampled-pairs.tsv`: ten pairs for every number of
  differing bases up to 49, and ten of the pairs that differ at 50 or
  more, each with both reads and the merged read. The pairs are picked
  by a number worked out from the name of the read, so the same pairs
  are picked every time the command runs on the same reads.

| Column | Meaning |
|---|---|
| `differences` | Bases of the overlap on which the two reads differ. |
| `read` | Name of the pair. |
| `outcome` | `merged`, or `reads differ too much` for a pair that was left out. |
| `left_out_because` | For a pair that was left out: which limit it misses, in a sentence, and which it keeps. Empty for a merged pair. |
| `overlap` | Bases that both reads cover. |
| `forward_overlap_start`, `reverse_overlap_start` | The first base of the overlap in each read as it is written here, counted from 1. |
| `forward_bases`, `forward_qualities` | The forward read without the unread end that was cut off, and the quality of each base as numbers with blanks between. |
| `reverse_bases`, `reverse_qualities` | The reverse read without its cut end, turned around (reversed and complemented) so that it reads the same way as the forward read. |
| `merged_bases`, `merged_qualities` | The merged read. For a pair that was left out, the read it would have given. |

Lay the two reads on each other at the starts of the overlap to see how
the pair was merged. Where the reads agree, the merged base is surer
than either and its quality is higher. Where they differ, the base of
higher quality is kept and its quality is lowered, because the other
read speaks against it: a base of quality 26 against one of quality 9
is kept with quality 17, and two good bases that differ leave a base
that is as likely wrong as right.

## As many pairs as PEAR

[PEAR](https://doi.org/10.1093/bioinformatics/btt593) merges a pair
whenever its best overlap passes a statistical test; how many bases
differ in the overlap does not matter to it. This command asks that the
reads agree on 90 % of the overlap and, like PEAR, sets no limit on the
number of differing bases. On a run with long overlaps (reads of 300
bases on fragments of 450) that merges nearly as many pairs as PEAR
does. usearch, with its limit of 5 differing bases, merges clearly
fewer on such a run.

To merge still more:

```
immunediscover preprocess merge-pairs R1.fastq.gz R2.fastq.gz merged.fastq.gz --min-identity 0.8
```

- `--min-identity 0.8` merges pairs that agree on 80 % of the overlap.
  With 0.7 a few more are merged. Lower values gain little: the wider
  the limit, the more often reads that agree in one place by chance
  keep it, and a pair with two overlaps that keep it is left out. Below
  0.69 the command refuses the share unless `--min-overlap` is raised
  ([limits that chance keeps](#limits-that-chance-keeps)). The table
  `merged.fastq.gz.identities.tsv` of any run says how many pairs each
  value it accepts would merge.
- The pairs that are gained are those whose reads disagree most. At
  every base where they disagree, the base of higher quality is kept
  and its quality is lowered, so these merged reads have more
  [expected errors](#expected-errors-of-a-read). They can be left out
  later by that number (`preprocess demultiplex --max-expected-errors`).
- PEAR also merges pairs that overlap by as few as 10 bases; here an
  overlap needs 16 shared bases unless `--min-overlap` asks for fewer.
  Those pairs are counted as "overlap too short", and `--min-overlap 10`
  merges them.

`scripts/compare-merging-with-pear.jl` in the source of the program
merges a run with PEAR and with this command under several settings and
prints how many pairs each merges, how many of PEAR's merged pairs are
merged here too, and whether the merged reads are the same. It prints
counts only.

Pairs that are not merged are not written. Their number and the reasons
are in the report and in [the log](commands.md#the-log-of-what-was-run).

## Fragments shorter than a read

When a fragment is shorter than the reads, each read runs through the
whole fragment and on into the adapter at the far end:

```
fragment        ──────────────────
read 1          ──────────────────▶▶▶▶    (the last bases are adapter)
read 2      ◀◀◀◀──────────────────
merged          ──────────────────
```

Such pairs are merged, and the ends that stick out are left out: they are
not part of the fragment. The report says how many pairs this concerned.
With `--discard-staggered` these pairs are left out instead.

## How qualities are combined

A quality Q stands for the probability p that the base is wrong:
p = 10^(−Q/10). Q 20 is one error in a hundred, Q 30 one in a thousand.

For a base of the overlap there are two readings with error probabilities
p₁ and p₂. Assuming that a wrong reading shows any of the three other
bases with the same probability:

- both readings agree: the base is wrong only if both made the same
  error,

    p = (p₁ p₂ / 3) / (1 − p₁ − p₂ + 4 p₁ p₂ / 3)

- the readings differ: the base of the better reading (p₁ < p₂) is kept,
  and it is wrong with

    p = p₁ (1 − p₂ / 3) / (p₁ + p₂ − 4 p₁ p₂ / 3)

The probability is turned back into a quality, rounded to the nearest
whole number and limited to 42 (`--max-quality`). Some examples:

| Read 1 | Read 2 | Same base | Different bases |
|---|---|---|---|
| Q 30 | Q 30 | Q 42 | Q 3 |
| Q 30 | Q 20 | Q 42 | Q 10 |
| Q 20 | Q 20 | Q 42 | Q 3 |
| Q 20 | Q 10 | Q 34 | Q 11 |
| Q 12 | Q 12 | Q 28 | Q 3 |
| Q 37 | Q 2 | Q 39 | Q 36 |

Two equally good readings that differ leave it open which is right: the
base of the first read is kept with quality 3, a coin toss. A good reading
against one the sequencer could not make (Q 2) stays nearly as good as it
was.

### Expected errors of a read

The error probabilities of the bases of a read add up to its **expected
number of errors**. A read of 450 bases that are all Q 30 is expected to
hold 0.45 wrong bases; with 1 expected error or less, a read most likely
holds none. The number says more than a mean quality, because a few very
poor bases decide it.

- The report gives the average over the merged reads.
- [`preprocess demultiplex`](commands.md#preprocess-demultiplex) computes
  it for every read from the qualities and writes it to the column
  `expected_errors`. Its option `--max-expected-errors` leaves out reads
  above a limit. Nothing is left out unless you ask for it.
- `search exact` and `discover alleles` carry it on: every row of their
  tables has the mean and the median over its reads, so that a sequence
  whose reads were read worse than the others can be seen
  ([how well a sequence was read](discover-alleles.md#how-well-a-sequence-was-read)).
- The number is counted to four decimal places, and that number is
  written into the name of each merged read (`read7;ee=0.1234;`),
  into the column `expected_errors` and held against
  `--max-expected-errors`. With FASTA output the qualities are gone, and
  `preprocess demultiplex` takes the number from the name: the same
  number, so the same reads are kept from the FASTQ and from the FASTA
  file of one run.

### What the name of a merged read says

The name of every merged read ends in what merging found:

```
read7;ee=0.1234;overlap=145;differences=3;
```

- `ee`: its expected errors, to four decimal places.
- `overlap`: the places at which its two reads lay on each other.
- `differences`: the bases of the overlap, read by both reads, on which
  they differed.

A merged read no longer shows where its two reads lay, so the name is
what carries this on. `preprocess demultiplex` reads it and sums it up
for every well: the mean overlap, the mean number of differing bases
and the reads that differed at all. A well whose reads disagree more
than those of its neighbours then shows in the table of wells and on
the plate of the web app. `--plain-names` leaves the names as they
came.

Reference: Edgar RC, Flyvbjerg H (2015). Error filtering, pair assembly
and error correction for next-generation sequencing reads.
*Bioinformatics* 31(21):3476–3482.

## What is taken from usearch

The cut of the unread end, the limits and their defaults, the choice of
the base where the reads differ and the qualities of the merged bases
are those of `usearch -fastq_mergepairs` (usearch 12, whose source is
public). The overlap of a pair is found in another way, described
[below](#where-this-command-differs-on-purpose).

| Here | usearch | Default |
|---|---|---|
| `--tail-quality` | `-fastq_trunctail` | 2 |
| `--min-tail` | `-fastq_tail` (a tail *longer* than this is cut; default 4) | 5 |
| `--min-length` | `-fastq_minlen` | 64 |
| `--min-overlap` | `-fastq_minovlen` | 16 |
| `--max-differences` | `-fastq_maxdiffs` (5 in usearch) | none |
| `--min-identity` | `-fastq_pctid` (in per cent) | 0.9 |
| `--discard-staggered` | `-fastq_nostagger` | off |
| `--min-merged-length` | `-fastq_minmergelen` | none |
| `--max-merged-length` | `-fastq_maxmergelen` | none |
| `--min-quality` | `-fastq_minqual` | none |
| `--max-quality` | `-fastq_qmaxout` | 42 |
| `--plain-names` | leaving out `-fastq_eeout` | off |

The filter that usearch applies in a separate step
(`-fastq_filter -fastq_maxee`) is `--max-expected-errors` of
`preprocess demultiplex`.

### Where this command differs on purpose

- **The overlap of a pair.** usearch looks for stretches on which the
  reads agree, lays the reads where the best stretch is, and tests the
  limits at that one place. A stretch that the fragment holds twice can
  then be the best one: the pair is laid in the wrong place and left
  out for differences that its true overlap does not have. An overlap
  without a stretch that agrees well (a short one with a difference
  near its end, or one whose differences are spread out) is not found
  at all. And of a pair that fits in more than one way, one way is
  taken and the merged read is written as if there had been no choice.
  Here every way of laying the reads is counted in full, the limits are
  tested on each, and a pair is merged only when exactly one way keeps
  them ([pairs that fit in more than one way](#pairs-that-fit-in-more-than-one-way)).
  Up to version 0.11.0 this command searched as usearch does.
- **Unread bases** are neither differences nor shared bases, and the
  merged read takes the base of the other read ([unread bases](#unread-bases)).
- **Limits that two unrelated reads keep by chance** are refused
  ([limits that chance keeps](#limits-that-chance-keeps)).
- The number of differing bases has no limit unless
  `--max-differences` is given; usearch allows 5. To set the limits of
  usearch, give `--max-differences 5`.
- The names of the merged reads end in their expected errors, the
  length of the overlap and the number of differing bases unless
  `--plain-names` is given; usearch writes the expected errors only
  with `-fastq_eeout`, with two significant digits, and nothing of the
  overlap. Here they have four decimal places, so that the number in
  the name is the number worked out from the qualities.
- Merged reads are written in the order of the input, whatever the number
  of processors.
- Read qualities above 42 are accepted.
- Files with different numbers of reads, or with read names that do not
  pair up, stop the command with an explanation.

Between versions of usearch: the manual of usearch 11 gives 41 as the
highest quality written and describes the cut of the unread end as "at the
first" base of quality 2 or lower. Use `--max-quality 41` for the former.

### Checking against your own usearch

The script `scripts/compare-merging-with-usearch.sh` of the source
repository runs both programs on the same pairs and prints only counts:
how many pairs each merged, and in how many merged reads the bases and the
qualities are the same. No read and no read name is shown. The script
gives `--max-differences 5`. Expect the two programs to differ on the
pairs named above: those that fit in more than one way, those whose
best stretch is not their overlap, and those with unread bases in the
overlap.

```
# the synthetic pairs that come with the source
USEARCH=/path/to/usearch scripts/compare-merging-with-usearch.sh

# the first 200,000 pairs of your own run
USEARCH=/path/to/usearch scripts/compare-merging-with-usearch.sh plate_R1.fastq.gz plate_R2.fastq.gz
```

## All options

See [`preprocess merge-pairs` in the list of commands](commands.md#preprocess-merge-pairs).
