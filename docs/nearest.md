# The built-in aligner

immunediscover compares reads with alleles itself, without BLAST. The
aligner is made for one job: finding a known gene, with the bases around
it, somewhere inside a read, and counting how the read differs from it.

It is used in two places:

- `immunediscover search nearest` writes the best matching allele of every read to
  a table.
- `discover alleles` uses it to assign reads to alleles (see
  [discover alleles](discover-alleles.md#search)). BLAST, which did this
  before, is kept as a legacy option.

## `search nearest`: the best allele of every read

```
immunediscover search nearest demux.tsv.gz IGHV.fasta hits.tsv.gz
```

- `demux.tsv.gz`: the reads. Either the table written by
  `preprocess demultiplex`, or a FASTA file.
- `IGHV.fasta`: the sequences to look for, for example the known alleles.
- `hits.tsv.gz`: the result, one row per read that matches an allele.
  Leave out `.gz` for an uncompressed file.

Reads are compared in both orientations. A read that matches no allele
well enough is left out of the result; the log says how many reads
matched.

A short sequence lies in reads by chance. A match is therefore reported
only when chance does not explain it
([short alleles](#short-alleles-and-chance)): an allele of fewer than
15 bases is not searched at all, and the run names it.

While it runs, a line shows how far it is, how many reads it handles per
second and how long it will still take:

```
Aligning [#########---------------]  39%  1,341,000 of 3,400,000 reads, 61,000 reads per second, about 34 s left
```

At the end the total time and the average speed are written. When the
messages go to a file instead of the screen, a plain progress line is
written every ten seconds.

### Options

| Option | Default | What it is for |
|---|---|---|
| `-i`, `--min-identity` | 0.9 | How near a read must be to an allele. 0.9 allows one difference (mismatch, inserted or deleted base) per ten bases of the allele; 0.8 one per five. Only the bases of the allele that lie inside the read and were read count: where the read ends inside the allele, half an allele may have half as many differences, and a base of the allele paired with an N is not counted. Lower values find more distant reads and take longer. A short allele never matches with more differences than chance leaves room for, whatever this value ([short alleles](#short-alleles-and-chance)). |
| `--min-coverage` | 0.5 | Smallest share of the allele that must lie inside the read. A read can end in the middle of a gene; with 0.5 at least half of the allele must be there. 1 keeps only reads that hold the allele from its first to its last base: a read that ends five bases before the end of the allele is left out, also where five deleted bases would fit `--min-identity`. |
| `-f`, `--format` | `table` | `table` for the columns below, `blast` for the twelve columns of `blastn -outfmt 6`. |
| `--match` | 2 | Score of two equal bases, 1 to 1000. |
| `--mismatch` | 3 | Cost of two different bases, 1 to 1000. |
| `--gap-open` | 5 | Cost of starting a gap (an inserted or deleted stretch), 0 to 1000. |
| `--gap-extend` | 2 | Cost of every base of a gap, 1 to 1000. |

The scores are those `blastn` uses. They do not decide which allele is
the nearest or how many differences a read has: that is counted, every
difference alike. They decide where gaps are placed when the same number
of differences can be written in several ways (three missing bases are
shown as one gap, not as three), and what a base of the allele beyond
the end of the read counts for. They rarely need changing.

### Output columns

| Column | Meaning |
|---|---|
| `well`, `donor` | Well and donor of the read. Only when the reads come from a demultiplexed table. |
| `read` | Name of the read. |
| `allele` | Name of the best matching sequence of the database. |
| `strand` | `+` if the read matches as written, `-` if its reverse complement does. |
| `identity` | Share of equal bases among the aligned positions that were compared (0 to 1): a pair with an N is left out. Never below `--min-identity`. |
| `differences` | Mismatches plus bases in gaps: how far the read is from the allele. It is the smallest number with which the allele can be laid on the read. A pair with an N is no difference. |
| `mismatches` | Positions where read and allele hold different bases. |
| `gap_bases` | Bases that the read has and the allele lacks, or the other way round. |
| `gaps` | Number of separate gaps. |
| `score` | Score of the alignment that is shown, with the scores above. It can be zero or negative for a read with many gaps that `--min-identity` still allows. |
| `read_start`, `read_end` | Where the match lies in the read as written (first base is 1). |
| `read_length` | Length of the read. |
| `allele_start`, `allele_end` | Which part of the allele is matched. 1 and the allele length when the read holds the whole allele. |
| `allele_length` | Length of the allele. |
| `coverage` | Share of the allele that lies inside the read (0 to 1), its bases paired with an N included. Never below `--min-coverage`. |
| `cigar` | The alignment, position by position: `=` equal, `X` different, `M` a pair with an N in the read or in the allele (neither equal nor different), `I` base only in the read, `D` base only in the allele. `120=1X175=` is 120 equal bases, one mismatch, 175 equal bases. |
| `sequence` | The matching part of the read, written in the orientation of the allele. With `differences` 0 this is the allele itself; otherwise it is what the donor's read holds in its place. |

In the `blast` format the columns are `qseqid`, `sseqid`, `pident`,
`length`, `mismatch`, `gapopen`, `qstart`, `qend`, `sstart`, `send`,
`evalue` and `bitscore`, as BLAST writes them, without a header. Bit
scores are computed as BLAST computes them. E-values are slightly larger
than BLAST's, because BLAST shortens the sequence lengths a little before
it computes them. This format is available with the default scores only.

### Examples

```
# which allele does every read of a plate resemble most?
immunediscover search nearest demux.tsv.gz IGHV.fasta hits.tsv.gz

# only reads that hold a whole allele, nearly unchanged
immunediscover search nearest demux.tsv.gz IGHV.fasta hits.tsv.gz --min-coverage 1 -i 0.98

# reads in a FASTA file, result in the layout of BLAST
immunediscover search nearest reads.fasta IGHD.fasta hits.blast --format blast
```

## How it differs from BLAST

BLAST looks for the stretch where two sequences agree best and stops
where agreement ends. A difference in the first or last bases of an
allele is therefore often cut off: the match is reported a few bases
shorter, and the difference is not counted.

The built-in aligner always compares the allele from its first to its
last base. A difference at the end of an allele is counted like one in
the middle, and the sequence that is reported has the full length of the
allele. The only place where an allele may be left incomplete is the end
of the read: if the read stops inside the gene, the rest of the allele is
not there to compare, and `coverage` tells how much was.

| | BLAST | Built-in aligner |
|---|---|---|
| Compared part of the allele | The stretch that agrees best | The whole allele, unless the read ends inside it |
| Difference at the first or last base | Often cut off | Counted |
| Short genes (D) | Need special settings | Aligned without special settings |
| Other software needed | BLAST+ 2.15 to 2.17 | None |
| Same result on every computer | Depends on the BLAST version | Yes |

## How it works

An allele is laid on the read in the way that needs the fewest
differences. A mismatch, an inserted base and a deleted base each count
as one difference. The best allele of a read is the nearest one: the
allele with the fewest differences per base. Of two alleles that are
equally near, the longer one wins, then the one that comes first in the
database file. The result is the same in every run and on every computer.

A base that was not read, written N in the read or in the allele, says
nothing: paired with any letter it is neither a difference nor an
agreement, and it costs nothing. Every other letter is the same only as
itself: an R in a read is the same as an R in an allele and different
from an A. The bases of the allele paired with an N are not compared,
and `--min-identity` and the chance limit hold for the bases that are.

Where a read ends inside an allele, the allele is compared as far as the
read goes. Every base of it that lies beyond the end of the read counts
as a fraction of a difference (two fifths with the default scores), so
that an allele that fits inside the read is preferred to one that does
not. Bases of the allele are left out only there: while the read goes
on, every base of the allele is compared with it.

A read matches an allele when, laid so, the allele has no more
differences than `--min-identity` allows for the part of it that lies
inside the read, no more than chance leaves room for at that length
(see below), and at least `--min-coverage` of it lies inside the read.
Of the ways to lay the allele that cost least, the scores single out
one (the bases of a gap together, a mismatch rather than a gap); that
is the way that is judged, and a read is never laid in a dearer way to
make it pass. The alignment that is reported is this one: its
`differences`, `identity` and `coverage` are the numbers the read was
judged by.

### Short alleles and chance

Eleven given bases lie unchanged in one of every five thousand reads of
400 bases, whatever the reads are; with one difference allowed in one
of 150, with two in every tenth or more. Such a match says nothing. Whether a match is evidence depends
on how many bases were matched and how many of them differ, and the
aligner holds every match to that:

| Bases of the allele that lie in the read and were read | Differences a match may have |
|---|---|
| fewer than 15 | no match, not even unchanged |
| 15 to 18 | 0 |
| 19 to 21 | 1 |
| 22 to 25 | 2 |
| 26 to 28 | 3 |
| 40 | 7 |
| 60 | 14 |
| 100 | 28 |
| 300 | 97 |

The numbers are the most differences at which one given place of a
random sequence still matches with a probability of at most one in a
thousand million; a plate has about a million different places. For
alleles of a hundred bases or more this is far more than
`--min-identity` lets pass, so nothing changes for V genes. For D genes
it decides: an allele of 16 bases matches only unchanged, and an allele
of 11 bases is not searched. The run names the alleles it does not
search, and stops if none is left.

To find short genes with differences, search them together with the
bases around them, which is what
[`discover alleles`](discover-alleles.md#how-the-flanks-are-found) does
with the flanks it learns from the reads.

Finding the nearest allele is done in steps that avoid work. No read is
given up in any of them: a read that is not settled in one step goes on
to the next.

1. **Alleles that lie in the read unchanged** are found first, by one
   pass over the read that looks for all alleles at once, in both
   orientations. Such a read needs nothing else. If several alleles lie
   in it unchanged, the longest is taken. A read with an N, or another
   letter that is no base, goes on to the next steps: an N is no
   difference from any allele.
2. **Candidates.** Every stretch of 10 bases of every allele is noted in
   an index. A read is cut into such stretches too, and the alleles that
   share at least two stretches with it are its candidates. The shared
   stretches also show where in the read the allele lies. Alleles that
   are nearly the same (the alleles of one gene, typically) form a group
   and are looked up together. Alleles shorter than 64 bases (D and J
   genes) are not left to shared stretches, of which a few differences
   leave none: they are compared with every read, at every place in it.
3. **Counting.** For every candidate the least cost of laying it on the
   read is counted with a method whose work grows with the differences,
   not with the length of the sequences or with the bases of the allele
   beyond the read (Landau and Vishkin). The allele is
   laid from every place in the read no further from a shared stretch
   than a match can stray: every inserted or deleted base moves what
   follows by one place, and a match has no more differences than
   `--min-identity` and chance allow, for the part of the allele that
   lies inside the read. Where a way of laying it that is no match
   might still cost less than the way found (with fewer bases beyond
   the read and more differences), it is looked for as far as a way of
   that cost can stray, because the way that costs least is the one
   that is judged. Counting stops as soon as a candidate costs more
   than the nearest allele found so far allows. A group is skipped as a
   whole when its first allele is already too far; a read that has
   nothing to do with an allele is dismissed here.
4. **Alignment.** The nearest allele is aligned to the read once, to
   place its gaps (the method of Gotoh, with separate costs for starting
   and extending a gap). This gives the positions, the CIGAR and the
   sequence that are reported. Mostly the cost alone tells whether an
   allele passes the limits. Where the same cost can be made up of
   differences and of bases beyond the read in ways of which one passes
   and another does not, or bases with an N might change the answer,
   the allele is aligned before it is accepted, because only the
   alignment tells which way it is laid.

A candidate is passed over without counting only when it shares too few
stretches with the read to be as near as the nearest allele so far: one
difference can remove only a limited number of shared stretches.

Equal reads are handled once. The work is spread over all processor
cores; set the environment variable `RAYON_NUM_THREADS` to use fewer.

## Limits

- An `N`, in a read or in an allele, says nothing: it is no difference
  and no agreement, and the bases paired with it are not compared. A
  read of Ns only is no evidence of anything, and the chance limit
  leaves it without an allele. Any other letter that is not one of the
  four bases is the same only as itself.
- A sequence of the database may have up to 100,000 bases: a gene with
  the bases around it. A longer one is refused.
- One row per read: the best allele. Reads that span two genes are
  reported for the better matching one.
- A read is expected to hold the gene in one piece. A stretch that the
  read has in addition, or lacks, counts base by base like any other
  difference.
- An allele of 64 bases or more is found through the stretches of 10
  bases it shares with the read: every allele that shares at least two
  of them with the read is compared with it, from every place that a
  match can start from and still hold one of them. One difference spoils
  at most ten such stretches, so an allele of `n` bases is found for
  certain with up to `(n - 11) / 10` differences: 5 in 64 bases, 28 in
  293 or in 300. The default `--min-identity` of 0.9 allows one or two
  differences more than that (6 in 64 bases, 29 in 293, 30 in 300). A
  read with just so many differences is found too, unless they are
  spread so evenly that fewer than two stretches of 10 bases are left
  whole, one difference in every ten bases from end to end: such a read
  gets no allele. With a lower `--min-identity` many more differences
  are allowed than are sure to be found, and a read whose differences
  are that dense and that evenly spread gets a more distant allele, or
  none. With differences at random places, at one difference in ten
  bases all reads of an allele of 300 bases are found; at one in five,
  about one read in ten of an allele of 100 bases is not found and none
  of an allele of 300 bases; at three in ten, nearly half and one in
  twenty. Alleles under 64 bases do not have this limit.
