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
3. **The overlap is found.** The two reads are laid on each other, without
   gaps, where they agree best. They must share at least 16 bases
   (`--min-overlap`).
4. **The overlap is checked.** The two reads may differ at up to 5 bases of
   the overlap, and must agree on at least 90 % of it (`--max-differences`,
   `--min-identity`). Pairs that differ more are left out: their reads
   are too uncertain, or they do not belong together.
5. **The reads are joined.** Outside the overlap the merged read is the one
   read that covers the place. Inside the overlap every base was read
   twice:
    - if both reads show the same base, it is kept and its quality goes
      up: two independent readings agree;
    - if they differ, the base with the higher quality is kept and its
      quality goes down.

    The new quality is computed from the two qualities as described by
    Edgar and Flyvbjerg (2015); see [how qualities are
    combined](#how-qualities-are-combined).

Nothing is aligned with gaps and no base is invented: a merged read holds
only bases that at least one of the two reads shows.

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

Three small tables beside the merged reads hold these numbers, for a
script or for the [web app](web-app.md), which draws them:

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
| no overlap found | The two reads share no stretch of 16 bases or more. The fragment is longer than the two reads together, the ends of the reads are too poor, or the two files do not belong together. | Check that R1 and R2 are from the same run. A library longer than the reads reach cannot be merged. |
| reads differ too much | The reads overlap, but differ at more than 5 bases or on more than 10 % of the overlap. With long overlaps (a 300-base read on each side of a fragment of 450 bases) the poor ends of both reads lie in the overlap, and five differences are reached quickly. | Raise `--max-differences` and lower `--min-identity`, and look at how the share of merged pairs changes; see [as many pairs as PEAR](#as-many-pairs-as-pear). Where the reads differ, the better base is kept. |
| forward / reverse read too short | After the unread end was cut off, less than 64 bases were left. | Usually a poor run or a poor cycle; little can be gained. |
| overlap too short | The overlap is shorter than `--min-overlap`. Occurs only when that option is set above 16. | |
| read runs past the other | Only with `--discard-staggered`; see below. | |
| merged read too short / too long, base of low quality | Left out by `--min-merged-length`, `--max-merged-length` or `--min-quality`. | These limits are yours; without the options nothing is left out for them. |

If less than half of the pairs are merged, a warning names the most
frequent reason. If 5 % of the pairs or more overlap but differ too
much, a line says so and names the two options that decide it.

## As many pairs as PEAR

[PEAR](https://doi.org/10.1093/bioinformatics/btt593) merges a pair
whenever its best overlap passes a statistical test; how many bases
differ in the overlap does not matter to it. This command follows
usearch and leaves out pairs whose reads differ at more than 5 bases or
on more than 10 % of the overlap. On a run with long overlaps (reads of
300 bases on fragments of 450) the poor ends of both reads lie in the
overlap, and PEAR merges clearly more pairs.

To merge about as many:

```
immunediscover preprocess merge-pairs R1.fastq.gz R2.fastq.gz merged.fastq.gz --max-differences 1000 --min-identity 0.8
```

- `--max-differences 1000` takes the limit on the number of
  differences away; `--min-identity` is then the only limit.
- `--min-identity 0.8` merges pairs that agree on 80 % of the overlap.
  With 0.7 a few more are merged. Lower values gain little, and the
  overlap that is found for a pair is then more often a wrong one.
- The pairs that are gained are those whose reads disagree most. At
  every base where they disagree, the base of higher quality is kept
  and its quality is lowered, so these merged reads have more
  [expected errors](#expected-errors-of-a-read). They can be left out
  later by that number (`preprocess demultiplex --max-expected-errors`).
- PEAR also merges pairs that overlap by as few as 10 bases; here an
  overlap needs 16 bases that are found as one stretch. Those pairs stay
  under "no overlap found".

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
- With FASTA output the qualities are gone.
  `--expected-errors-in-name` writes the number into the name of each
  merged read, as usearch does (`read7;ee=0.12;`, two digits), and
  `preprocess demultiplex` takes it from there.

Reference: Edgar RC, Flyvbjerg H (2015). Error filtering, pair assembly
and error correction for next-generation sequencing reads.
*Bioinformatics* 31(21):3476–3482.

## The same procedure as usearch

The procedure is that of `usearch -fastq_mergepairs`, step by step and
with the same defaults: the cut of the unread end, the search for the
overlap, the test of the overlap, the choice of the base where the reads
differ and the qualities of the merged bases. It follows usearch 12, whose
source is public.

| Here | usearch | Default |
|---|---|---|
| `--tail-quality` | `-fastq_trunctail` | 2 |
| `--min-tail` | `-fastq_tail` (a tail *longer* than this is cut; default 4) | 5 |
| `--min-length` | `-fastq_minlen` | 64 |
| `--min-overlap` | `-fastq_minovlen` | 16 |
| `--max-differences` | `-fastq_maxdiffs` | 5 |
| `--min-identity` | `-fastq_pctid` (in per cent) | 0.9 |
| `--discard-staggered` | `-fastq_nostagger` | off |
| `--min-merged-length` | `-fastq_minmergelen` | none |
| `--max-merged-length` | `-fastq_maxmergelen` | none |
| `--min-quality` | `-fastq_minqual` | none |
| `--max-quality` | `-fastq_qmaxout` | 42 |
| `--expected-errors-in-name` | `-fastq_eeout` | off |

The filter that usearch applies in a separate step
(`-fastq_filter -fastq_maxee`) is `--max-expected-errors` of
`preprocess demultiplex`.

Where this command differs on purpose:

- Merged reads are written in the order of the input, whatever the number
  of processors.
- Read qualities above 42 are accepted.
- Files with different numbers of reads, or with read names that do not
  pair up, stop the command with an explanation.
- `--min-overlap` below 16 also lowers the shortest stretch the search
  accepts (in usearch: `-minhsp`).

Between versions of usearch: the manual of usearch 11 gives 41 as the
highest quality written and describes the cut of the unread end as "at the
first" base of quality 2 or lower. Use `--max-quality 41` for the former.

### Checking against your own usearch

The script `scripts/compare-merging-with-usearch.sh` of the source
repository runs both programs on the same pairs and prints only counts:
how many pairs each merged, and in how many merged reads the bases and the
qualities are the same. No read and no read name is shown.

```
# the synthetic pairs that come with the source
USEARCH=/path/to/usearch scripts/compare-merging-with-usearch.sh

# the first 200,000 pairs of your own run
USEARCH=/path/to/usearch scripts/compare-merging-with-usearch.sh plate_R1.fastq.gz plate_R2.fastq.gz
```

## All options

See [`preprocess merge-pairs` in the list of commands](commands.md#preprocess-merge-pairs).
