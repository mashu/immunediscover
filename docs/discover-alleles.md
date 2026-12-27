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

1. **Gives every allele its surroundings (flanks).** The reads that
   contain an allele show which bases stand before and after it. They
   are recorded (20 on each side by default), and the allele is searched
   together with them. No allele is searched by itself: the flanks say
   where an allele starts and ends, and, for a short allele such as a D
   gene, that the place is its gene at all. An allele that no read
   contains is searched in the flanks of its gene
   ([how the flanks are found](#how-the-flanks-are-found)). What
   follows an entry of the database in a read is not always its flank:
   the read may show a longer allele, and the entry may be a piece of
   its gene ([where a gene ends](#where-a-gene-ends)).
2. **Assigns every read to the allele it is nearest to**, flanks
   included, with the aligner built into the program
   (see [Search](#search)). A match that chance alone could give, a few
   bases with many differences, is left out. A read that holds two
   genes at two places (one molecule that reaches from one gene to the
   next) counts for both, as in `search exact`: beside the best match
   of a read, the rest of the read is searched again. A read is written
   with A, C, G and T, and N for a base that was not read; a read with
   any other letter (`-`, `X`, ...) cannot be compared base by base, on
   either strand, and is left out: the run says how many, with the
   first of them. A database entry with such a letter is refused.
3. **Groups identical reads** within each donor: reads whose matched
   part is the same are one row. The number of reads in a group is its
   `full_count`. A read that shows the same sequence with one base of
   the flanks read wrongly counts with the group it differs from
   ([two levels of counting](#two-levels-of-counting)). With
   `--absorb-errors`, reads that differ in one base of the sequence
   itself are counted with it too
   ([reads with a sequencing error](#reads-with-a-sequencing-error)).
4. **Cuts the flanks off again**, leaving the sequence the reads show
   in place of the allele (`sequence`). A base that could be the
   allele's or the flank's is the allele's, at both of its ends alike
   ([where a gene ends](#where-a-gene-ends)).
5. **Finds out what that sequence is, by itself.** The sequence is
   looked up among the alleles of the database: an identical allele is
   its name, and any other sequence belongs to the allele from which it
   differs in the fewest bases (`nearest_allele`, `db_distance`). A
   base that the database holds as `N` differs from none; of two alleles
   as near, the one with more bases read is taken. Where most reads of
   a new sequence lie in another gene, it is the nearest allele of that
   gene ([the gene of a new sequence](#the-gene-of-a-new-sequence)). This
   is asked once, of the reads of all donors, so the same sequence has
   the same name and the same gene in every donor.
6. **Removes what cannot be reported**, whatever its reads: rows whose
   flanks could not be cut off, sequences with a letter that is no base
   (`N`), sequences further than `--max-distance` from every allele,
   pseudogenes (with `--pseudogenes`), and sequences shorter than
   `--min-relative-length` of their allele. They are not counted, and
   the other sequences are not compared with them.
7. **Counts per sequence.** The same sequence can sit in slightly
   different surroundings; `count` adds them all up, and `ratio`
   compares it with the sequence that has the most reads of the gene in
   the donor.
8. **Applies the thresholds** (below).
9. **Names the sequences.** A sequence of the database keeps its name.
   Any other sequence, also one that fits an allele with `N`, is named after its nearest allele plus `_S` and
   four digits derived from the sequence, for example
   `IGHV1-69*01_S1234`. The same sequence gets the same name in every
   donor of a run, and in every run as long as no other sequence draws
   the same digits ([names across runs](#names-across-runs)).
10. **Adds the evidence columns** (see [evidence](evidence.md)).

Results are per donor: one row per sequence found in a donor. The rest of
the plate is used only to learn the surroundings (step 1) and the rates
behind the evidence (step 10).

### The gene of a new sequence

A gene is a place in the genome, and what stands around a sequence in the
reads tells the place. The bases of a new allele alone do not always: the
D genes IGHD1-1 and IGHD1-20 differ in one base of 17, and a new allele
of the one can be as near to the other. Taken for an allele of the wrong
gene, it would make that gene heterozygous and its own homozygous.

So a new sequence belongs to the gene to which most of its reads were
matched, flanks included, and is named after the nearest allele of that
gene, even if an allele of another gene is nearer by itself. This holds
only between genes whose flanks the reads show: flanks lent by a relative
tell no place. A pseudogene (`--pseudogenes`) is a gene like the others
here: a new sequence that lies in one is left out. A sequence of the
database is the allele it is there, wherever it lies.

Of all sequences that differ from a KIARVA allele in one base, about 1 in
100 for the D genes, 3 in 10,000 for the V genes and none for the J genes
are as near to an allele of another gene. Of a gene that lies twice in the
genome with the same surroundings, no read tells which copy it is from.

### Names across runs

The four digits of a name are worked out from the bases of the
sequence, so a sequence is named alike wherever it is found. Four
digits are ten thousand names, though: two different sequences that
are named after the same allele draw the same digits once in ten
thousand pairs. Within a run this is seen, and one of the two gets six
digits (which one is decided by the sequences, not by their order). A
run that finds only one of the two cannot know of the other and gives
it the four digits. So, rarely, a sequence has one name in one run and
another in the next, and one name stands for two sequences in two runs.
A sequence as near to two genes can also be named after another allele
in a run whose reads do not show the flanks of both.

Nothing is lost by it, but it has to be known where results of several
runs are put together: `fasta merge` refuses files in which one name
stands for two sequences and names them, and `table to-fasta --not-in`
renames a sequence whose name the given file has for another. Where
runs are compared row by row, compare the column `sequence`, which is
the allele, and not `allele_name`, which is its label.

## How the flanks are found

A short sequence lies somewhere in most reads by chance: a D allele of
16 bases is found, unchanged, in reads that have nothing to do with it,
and with one or two differences allowed in nearly every read. The same
allele between the bases that surround it in the genome is found only
where it is. So every allele is searched with its flanks, and the flanks
are learned from the reads of the plate, which works for any primers and
any species.

Every allele gets its flanks in the first of these ways that gives any:

| | Where the flanks come from | `source` |
|---|---|---|
| 1 | **Its own reads.** The reads that contain the allele unchanged. | `reads` |
| 2 | **Its gene.** The reads that contain any allele of its gene unchanged. An allele that no donor of the plate carries lies where the other alleles of its gene lie. | `gene` |
| 3 | **Reads that are near it.** Where no read contains any allele of a gene unchanged (a database from another species, or one that lacks the alleles of your donors), a read counts for the allele it is nearest to, within `--flank-max-distance`. Then, again, the reads near the other alleles of its gene. | `near reads`, `near reads of the gene` |
| 4 | **Its nearest relative.** If the reads gave no allele of its gene any flanks, the flanks of the allele of another gene that is nearest to it in sequence. | `relative` |

Ways 2 and 4 lend an allele flanks that no read was seen to give it.
That is what lets a new allele of a gene be found whose known alleles
none of your donors carries. `--no-borrowed-flanks` switches both off;
an allele without flanks is then not searched, and the run says which.

**The flanks may vary.** The reads of one allele do not all show the same
bases around it: most differences are errors of reading, some are real
(a base that differs between donors, a second copy of the gene at
another place). The reads are therefore sorted into *versions* of the
flanks:

- Flanks that differ from one another in few bases are one version:
  at most `--max-flank-variation` of their bases, by default 0.15, which
  is 3 bases in 20. A changed, a missing and an added base each count as
  one. The sequence of a version is what most of its reads show, base by
  base.
- The version most reads show is searched if at least 3 reads show it.
- A further version is searched as well if at least `--min-flank-share`
  of the reads of the allele show it (by default 0.05) and at least 3
  reads do; at most four versions per allele are searched.

Reads that show an allele but do not agree on the bases beside it give
it no flanks: no 3 of them show the same version. That is so when the
reads end at the allele (reads that were cut to the gene), and when
every read has other bases there. The allele then gets its flanks in
one of the further ways, and the run names it and its reads, because
the flanks of another gene need not fit them (see
[Troubleshooting](#troubleshooting), "Reads hold alleles unchanged, but
do not agree on the bases beside them").

Reads whose flanks are a little off the recorded version are still
matched: the aligner allows differences in the flanks as it does in the
allele (`--min-identity`), and `--min-flank-identity` decides how well
the flanks must fit when they are cut off again.

**What guards the flanks.** A flank learned from reads that do not show
the allele would be a flank of something else. Two rules keep that from
happening, and both follow from how likely a match is by chance at the
length of the allele:

- A read that does not contain an allele unchanged counts for it (way 3)
  only with fewer differences than chance could produce: at most one
  difference per 20 bases of the allele, and for a short allele fewer or
  none. A D allele under 22 bases learns its flanks from unchanged reads
  only, whatever `--flank-max-distance` says.
- An allele so short that a single error of reading can turn another
  sequence into it (under 19 bases) is checked against its neighbours:
  its own reads are used only if the reads that show a sequence one base
  away, in the same flanks, are at most fifty times as many. Otherwise
  its reads are those reads with an error. This is looked at in the
  plate as a whole and in every donor by itself, and one donor that
  shows the allele with at least 3 reads is enough: an allele that is
  rare on the plate is still what its carrier shows.

At the start of a run the messages say how the alleles came by their
flanks:

```
Flanks: 22 of 561 alleles are in the reads unchanged and have the flanks the reads show
  59 alleles that the reads gave no flanks take those of the other alleles of their gene, 480 those of the allele nearest to them
  41 genes of which no read shows an allele, unchanged or with the differences in brackets at most, take the flanks of another gene: IGHV1-24 (14), IGHV1-45 (14), IGHV1-46 (14), IGHV1-58 (14), IGHV1-69 (14), IGHV1-69-2 (14), IGHV1-8 (14), IGHV2-26 (15) and 33 more. A gene that is not on the plate is rightly among them. A gene that is on the plate, in alleles further from the database than that, is found only where the flanks of the other gene fit its reads, and a short gene (D) then not at all: --flank-max-distance looks for reads with more differences
Search database: 561 sequences (.immunediscover/alleles/576a444b343f911e/IGHV-with-flanks.fasta); their flanks are listed in .immunediscover/alleles/576a444b343f911e/IGHV.flanks.tsv
```

The third line names the genes that got their flanks in way 4. On this
plate they are the genes its primers do not amplify, which is as it
should be. A gene you know to be on the plate has no business in that
list: if it is there, its reads are further from every allele of the
database than the number in brackets, and `--flank-max-distance` is the
option to raise.

The table named in the last line lists every sequence that is searched:
`name` (the allele, `.f` and the number of the version), `allele`,
`prefix` and `suffix` (the flanks), `reads` (how many reads show them)
and `source` (the way they were found, as in the table above). Look
there when an allele you expect is missing from the result.

**Runs without flanks.** `--flank-before 0 --flank-after 0` searches the
alleles as they are. V genes are long enough to be found this way, but
the reads then do not show where the gene ends: every sequence is cut
where its nearest allele ends in the database. An allele that goes on for
a base more is reported as the known allele, and one with a base added or
missing within the last few bases with other differences than it has; the
run says so. Take flanks wherever the reads reach beyond the gene. An
allele that is too short to be told from chance without flanks (under 15 bases)
is then not searched, and matches of short alleles are kept only with as
few differences as chance does not produce; the run names the alleles it
leaves out. For D genes keep the flanks of the preset. In reads that
were cut to the gene the read ends where the allele ends, so no base
lies between them: such a run needs `--min-edge 0` as well (the preset
for D genes sets 10), and every message that proposes a run without
flanks names all three options.

### Where a gene ends

Every sequence that is reported is cut out of a read at two places:
where the flank before the gene ends and where the flank after it
begins. The entry of the database does not say by itself that the gene
ends where the entry ends. A new allele can be a known one with a base
more, and an entry can be a part of its gene. **A gene goes on for as
long as something shows that it does.** This is one rule, and it is
asked three times:

| Who shows it | What follows |
|---|---|
| **The database**: a longer entry of the gene goes on where a shorter one ends. | The shorter entry is a [piece](#pieces-of-longer-entries) and learns no flanks. |
| **The reads**: the flank of the gene begins at once behind an entry in some reads, and after one or more further bases in others (below). | The reads with further bases are reads of a longer sequence. They teach the entry no flanks, and are reported with these bases. |
| **The read that is cut**: a base at the border could be the allele's or the flank's with equally many differences. | It is the allele's. |

**The end of a gene in the reads.** The flank of a gene begins in the
same place whatever allele a donor carries. If the known allele ends in
`GAGA` and `CACAGTG...` follows, then `GAGAT` and `CACAGTG...` is an
allele with a base more, although its reads hold the known allele
unchanged. When the reads of a gene (the reads of all its alleles
together) show a flank and also the same flank after further bases, on
the same side, the run decides which of the two is the end of the gene:

1. Both must be shown by a donor and not only by errors: by at least 3
   of the reads in which the donor shows an allele, and by at least
   `--min-flank-share` of them. (If no donor has that many reads, an end
   that 3 reads of the plate show can be taken.)
2. The other genes of the plate decide: the end is taken behind which
   the flank begins like the flanks of more of them (the first 7 bases
   are compared). Genes of one kind end at the same signal: V, D and J
   genes at the heptamer of their recombination signal, J genes behind
   at the splice site.
3. If no other gene begins like either of the two, or as many like the
   one as like the other, the alleles of the gene in the database decide:
   the end is taken that reads show behind more of them.
4. If that does not tell either, the end that most reads show is taken.

An allele can also be shorter than the known one by its last bases. If
those are the bases the flank begins with, its reads hold the known
allele unchanged: `...GAGA` and `CACAGTG...` hold an entry `...GAGAC`,
and behind that stands `ACAGTG...`, a flank that begins a base late. The
run looks for the beginning of the flank inside the entry as well, up to
6 bases from its end, and takes the flank from there: when the other
genes say so (2.), when reads show the same entry before the whole flank,
too, or when a shorter entry of the gene in the database ends in that
place. An entry of which none of this holds ends where the database says.
Before the gene it is all the same, seen from the other side.

The run names every gene that ends in two places by its reads, the two
places, the choice and what decided it:

```
  IGHV3-15 ends in two places by its reads: after the last base of its alleles stands CACAGTG in 533 reads and T + CACAGTG in 1,853 reads. T is taken for a base of the gene (a read with it holds a longer sequence, and is reported with it): the flanks of 6 other genes begin with CACAGTG too
```

It is a warning when only the number of reads decided (4.), because then
nothing says that the choice is right: a longer allele that most donors
carry looks like a flank with one base more. The other genes choose
between ends that reads of the gene show, and do not replace them. If
all reads of a gene have the same bases between its entries and the
signal of the other genes, the gene is taken as the database has it, and
a warning says that it may go on. In both cases an entry of the database
that goes to the end of the gene decides it: put the longer sequence
into the database under the name of the gene, and run again.

There is a case the reads cannot decide. The bases in front of V genes
differ from gene to gene: no signal stands there that the genes share. If
a new allele has a base more or fewer at its beginning, and no donor
shows an allele as long as the entry, then nothing tells whether the base
is of the gene or of the flank; the number of reads decides, or the
length of the entry, and the warning above is all the run can say. Look
at the first bases of the new alleles of such a gene yourself.

Two flanks are recognized as one flank and the same flank further on
from 7 bases on. So an allele that is longer than the known one by
nearly as many bases as the flank has (14 or more of 20) is not seen in
this way.

**A base at the border.** A read that shows `...TGG` where the flank
ends in `TG` and the allele begins with `A` has a `G` more. It can lie
in the flank or in the allele, and the read is as near to both. It is
taken for a base of the allele, so the run reports an allele with a base
more. The same holds for a base that is missing at the border where two
equal bases stand on its two sides, and it holds at both ends of the
allele. A true difference of the flank directly at the border is then
reported as an allele that is one base longer or shorter: look at the
column `sequence_with_flanks` where a new allele differs only in its
outermost base.

### Pieces of longer entries

A database may hold a gene whole and, under a name of its own, a part
of it: a partial record, an allele cut at other places, two databases
put together. Such a part does not say where the gene ends; the longer
entry shows that the gene goes on. An entry is taken for a **piece** of
a longer entry of its gene (the same name before the `*`) when it lies
in a part of that entry

- letter for letter (an `N` agrees with any base), or
- with differences, but cut where the two agree: on every side on which
  it is shorter, its outermost 7 bases are those of the longer entry.
  Over its whole length it differs in no more places than
  `--max-distance`, in fewer than chance explains at its length, and in
  fewer than from the longer entry as a whole. A shorter allele whose
  last bases are others (alleles of one gene do end a few bases apart)
  is no piece and is left as it is.

The run says at its start which entries are pieces, inside which entry
they lie and how many bases they lack on which side, for example:

```
warning: 1 entry of IGHV.fasta is a piece of a longer entry of its gene: IGHV1-2*98 lies in IGHV1-2*02 and lacks 156 bases after its last base. ...
```

More than eight are listed in `<alleles>.pieces.tsv` in the work folder
(`entry`, `inside`, `differences`, `bases_lacking_before`,
`bases_lacking_after`). What follows a piece in a read is the gene, not
a flank, so a piece learns no flanks from the reads and lends none to
the other alleles of its gene. Where flanks are lent, a piece is
searched between the flanks of the longer entry it lies in: a read in
which the gene ends where the piece ends fits them and is named after
the piece. Without flanks, or with `--no-borrowed-flanks`, a piece is
not searched: it would lie unchanged in every read of its gene. A read
that holds a piece and goes on as the gene fits the longer entry
better: it is matched to the longer entries, cut at the ends of the
gene, and named by the sequence it holds. A new allele whose difference
lies in the bases the piece lacks is reported as it would be without
the piece, and a donor that carries a known allele whole is reported
with it. Nothing has to be done about a piece; an entry that is only a
partial record of an allele can also be taken out of the database.

A gene whose entries all end at the same places has no longer entry to
show that it goes on. If its reads show no other end either
([where a gene ends](#where-a-gene-ends)), its entries are taken as they
are: what the reads show beyond their ends is learned as their flanks,
and a sequence of such a gene is reported as long as its entries. Bases
of the gene beyond the entries are then part of the flanks and are cut
off with them; a difference there is not seen.

## The thresholds that decide what is reported

| Option | Default | What it is for |
|---|---|---|
| `-c`, `--min-count` | 5 | Minimum reads of a sequence in a donor (`count`: all reads that show the sequence, whatever its flanks). Raise it to remove rare errors; lower it for shallow donors. |
| `-r`, `--min-ratio` | 0.1 | Minimum reads of a sequence relative to the best allele of the same gene in the donor (`ratio`). 0.1 keeps sequences with at least a tenth of the reads of the gene's top allele. Errors usually stay far below; an allele on one chromosome next to an allele on the other is near 1. |
| `--min-full-count` | as `--min-count` | Minimum reads that show the sequence with the same flanks (`full_count`; a read with one base of the flanks read wrongly counts with the others, see [two levels of counting](#two-levels-of-counting)). Lower it to keep sequences whose reads are spread over several versions of the flanks. It cannot be larger than `--min-count`. |
| `--min-full-ratio` | as `--min-ratio` | Minimum of those reads relative to the best of the same gene in the donor (`full_ratio`). |
| `-d`, `--max-distance` | 20 | Maximum differences from the nearest database allele. A sequence further from every allele is not reported, and the other sequences are not compared with it (their `ratio` does not count it). Lower it to keep only close relatives of known alleles. |
| `-l`, `--min-length` | 290 | Minimum length of the part of the read that matches (allele plus surroundings). Removes fragments. Must be much smaller for D and J genes (see presets). |
| `--min-relative-length` | 0.6 | Minimum length of the found sequence relative to its nearest database allele. Removes truncated sequences; they too are left out before the reads are counted. |
| `--flank-variants` | 1 | How many versions of the surroundings to report per allele. 1 reports the best supported one. |

At the end of a run a chart shows what every threshold left of the
sequences found, in the order the thresholds are applied:

```
Left after each threshold (rows: a sequence with its flanks in one donor)
  found                         ███████████████████████ 3,244
  after cutting off the flanks  ███████████████████████ 3,244
  after only A, C, G and T      ███████████████████████ 3,244
  after --max-distance          ███████████████████████ 3,244
  after --min-relative-length   ███████████████████████ 3,244
  after --min-full-count        █████████▏              1,295  1,949 removed
  after --min-full-ratio        █████████▏              1,295
  after --min-count             █████████▏              1,295
  after --min-ratio             █████████▏              1,295
  after --min-length            █████████▏              1,295
```

The first lines are what cannot be reported whatever its reads (step 6),
the others the thresholds on the reads. In this example all that was
removed had fewer reads than `--min-full-count`. A threshold further
down that removes nearly everything that is left is the one to
reconsider.

### Two levels of counting

A sequence can sit in slightly different flanks in the reads of one
donor. The reads are therefore counted at two levels, and each level has
its own thresholds:

| Level | Columns | Thresholds |
|---|---|---|
| the sequence, whatever its flanks | `count`, `ratio` | `--min-count`, `--min-ratio` |
| the sequence in one version of its flanks | `full_count`, `full_ratio` | `--min-full-count`, `--min-full-ratio` |

A read in which one base of the flanks was read wrongly is no version of
its own. It counts with the version it differs from (one base another,
missing or added), when it stands alone or with at most one in a hundred
of the reads of that version; the run says how many reads were counted
this way. Without this a sequence would lose a third of its reads at
this level to errors beside it (40 bases of flanks, one wrong base in a
hundred), and a sequence with reads enough would not be reported. What
stays spread over several versions are true differences: two reads or
more that agree on another base, or reads that differ in two bases
([Counts](columns.md#counts)). Reads in which a base of the flanks was
not read (an `N`) count with the version they agree with at every base
that was read, however many they are: a base that was not read is no
difference.

Unless you set them, the thresholds of the second level are those of the
first, so one number decides both. Set `--min-full-count` lower (down to
1) when sequences with enough reads in total are still lost because
their reads are spread over several versions of the flanks; such
sequences are listed with their donors in
`<output>.flank-split.tsv.gz`, and a warning says how many there are per
gene.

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

**Where the numbers come from.** They were chosen by trying, and not
derived. Those of `-g V` were set to find the alleles known to be in one
cohort, with the V genes of the human heavy chain; those of D and J on
the same cohort. They were then tried, unchanged, on made-up plates of the
genes of all seven human loci in their real surroundings
(`scripts/check-genomic.py`), and lost no allele there with 20 reads or
more. `--min-length 283` is the one that depends most on the gene: it
counts the bases beside the gene as well, up to `--flank-before` and
`--flank-after`. The V genes of the T cell receptor alpha chain are
263 to 290 bases long, and of a gene of 263 bases nothing is reported
when reads show fewer than 20 bases beside it, both sides together and
indices included. Set it lower for V genes shorter than that, as other
species can have them.

**How much hangs on them.** Each number was moved well away from its
preset, on made-up plates of 48 donors with 1,500 reads each, for V genes
(IGHV, IGKV, TRAV, TRGV), D genes (IGHD, TRBD, TRDD) and J genes (IGHJ,
TRBJ, TRAJ). Held against what the donors have were the alleles in the
tables, known and new, and the genotypes:

| Option | Tried | What changed |
|---|---|---|
| `--min-ratio` | V 0.01 to 0.15; D and J 0.05 and 0.35 | Nothing for V. At 0.35, 2 of 29 new IGHJ alleles and 2 of 19 new TRDD alleles were lost |
| `--min-length` | V 230 and 295 | Nothing |
| `--min-flank-identity` | 0.4 and 0.75 | Nothing |
| `--min-relative-length` | 0.3 and 0.8 | Nothing |
| `--max-distance` | V 7 and 28; D 4 and 20; J 5 and 20 | Nothing |
| `--min-count` | V and D 3 and 10 | At 10, a few genotypes more were undecided |

So on a plate that worked, no preset stands on an edge. On one that did not
(24 donors, 40 molecules of a gene to begin with, twice the copying errors,
one read in 20 a chimera, alleles copied very unequally) `--min-ratio` of
the V genes decides how many errors get into the table. No new allele with
20 reads or more was lost at any of these values:

| `--min-ratio` | 0.01 | 0.035 (`-g V`) | 0.05 | 0.1 | 0.2 |
|---|---|---|---|---|---|
| False rows in the table: IGHV, two plates | 22, 6 | 4, 1 | 1, 1 | 0, 0 | 0, 0 |
| False rows in the table: TRAV, two plates | 29, 19 | 5, 2 | 2, 1 | 0, 1 | 0, 0 |
| False sequences that two donors have (`table to-fasta --min-donors 2`), all four plates | 8 of 56 | 1 of 49 | 0 of 48 | 0 of 48 | 0 of 48 |

The column `evidence` was below 1 in all 12 false rows of the preset, and in
10 of the 281 rows of true new alleles.

The preset is lower than these plates call for. It was set to find alleles
known to be in real donors, and a made-up plate is no proof against that:
primers that hardly fit an allele can make it fainter than it is on any of
these. Where chimeras or copying errors are many, give `--min-ratio 0.1`,
and look at the evidence columns either way.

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
| `-p`, `--pseudogenes <FASTA>` | Pseudogenes. They are searched like the alleles, and a sequence that is one of them, or at least as near to one of them as to any allele, is not reported, so that pseudogenes do not appear as new alleles. A sequence listed both here and among the alleles is refused. |
| `--work-dir <DIR>` | Where intermediate files are kept (default `.immunediscover`): the sequences that are searched with the table of their flanks and, with `--assign-with blast`, the BLAST results, so that a second run does not work them out again. It is safe to delete. |
| `--ignore-cache` | Ignore what earlier runs stored and work everything out again. The stored files are reused only when the reads (what their file holds, by its checksum and size, as the [record of a run](commands.md) keeps it), the alleles and pseudogenes (their names and sequences) and the settings of the flanks are unchanged, which the program checks itself; this option is for the case that you want to be sure. |
| `--write-unfiltered` | Also write `<output>.unfiltered.tsv.gz`: every sequence before the thresholds. Useful to see what a threshold removed. |
| `--no-evidence` | Leave out the evidence columns. |
| `--absorb-errors` | Count reads one difference away from a more abundant sequence with that sequence ([reads with a sequencing error](#reads-with-a-sequencing-error)). Off unless given. |
| `--absorb-max-share` | With `--absorb-errors`: the largest group of identical reads that is taken in, as a share of the sequence it goes to (default 0.01). |

### Flanks: the surroundings of the alleles

[How the flanks are found](#how-the-flanks-are-found) explains what
these options act on.

| Option | Default | What it is for |
|---|---|---|
| `--flank-before` | 20 | Bases recorded before the allele. |
| `--flank-after` | 20 | Bases recorded after the allele. |
| `--flank-max-distance` | one difference per 20 bases of the allele | For alleles of genes that no read contains unchanged: how many differences a read may have from an allele and still be used to learn its flanks. It is never more than one difference in 10 bases of the allele (29 for an allele of 296 bases): reads further away are not looked for, because looking for them takes hours instead of seconds, and the run says so when the number you gave is more than that. It is also never more than chance allows at the length of the allele, so a short allele learns from unchanged reads only. Set it to 0 to learn from unchanged reads alone. |
| `--max-flank-variation` | 0.15 | How much the flanks of one allele may differ from read to read and still be one version of its flanks: the largest share of the bases of a flank that differ. 0.15 is 3 bases in 20. Reads whose flanks differ more show another version. |
| `--min-flank-share` | 0.05 | The smallest share of the reads of an allele that must show a further version of its flanks for that version to be searched as well. The version most reads show is always searched; at most four are. The same share of the reads of a donor must show an [end of a gene](#where-a-gene-ends) for it to count as one. |
| `--no-borrowed-flanks` | off | Do not lend flanks to alleles that the reads gave none. By default such an allele takes the flanks of the other alleles of its gene or, if the reads gave its gene none, those of the nearest allele of another gene, so that every allele is searched. With this flag it is not searched. |
| `--min-flank-identity` | 0.75 | How well the flanks must match the read when they are cut off again (step 4): the share of the bases of a flank that the read matches with equal bases. A sequence whose flanks match worse on either side is dropped. Lower it if many reads are lost in "failed trimming". |
| `--flank-variants` | 1 | How many versions of the surroundings to report per sequence (rows with the same `sequence` in different flanks, numbered by `flank_index`). |
| `--keep-untrimmed` | off | Also write the rows whose surroundings could not be cut off, under the sequences: those with at least `--min-count` and `--min-full-count` reads. They have no `sequence`, no `db_distance`, no `ratio` and no `full_ratio`, the columns of the plate and of the evidence are empty, and their `allele_name` is the allele the reads were matched to with `_untrimmed`. For troubleshooting: nothing is counted with them or compared with them, so the rows of the sequences are the same with and without this flag. Do not pass such a table on to `analyze` or `table to-fasta`. |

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
the reason in the messages, and `--keep-untrimmed` writes those with
enough reads under the sequences of the result, for a look (with both
options, the unfiltered table holds all of them).

### Search

| Option | Default | What it is for |
|---|---|---|
| `--min-coverage` | 0.1 | Minimum share of the allele and its surroundings that lies in the read. |
| `-e`, `--min-edge` | 0 | Minimum bases between the allele and each end of the read: the bases of the flanks the read holds beyond the allele and the bases of the read beyond those. A read that does not hold the allele whole at one end has none there. Removes alleles cut off by the read end; 0 removes nothing. A run that this leaves without any read says so. |
| `--assign-with` | `builtin` | Which program compares the reads with the alleles: `builtin` (part of immunediscover, nothing else needed) or `blast` (legacy: NCBI BLAST+, which must be installed; see [below](#blast-legacy)). |
| `--blast-args` | megablast settings | Legacy, only with `--assign-with blast`: extra settings passed to `blastn`. Change only if you know BLAST. |
| `-i`, `--min-identity` | 0.7 | For the built-in aligner: how near a read must be to an allele (with its surroundings) to be given to it. 0.7 allows three differences per ten bases, counted over the bases of the allele and its surroundings that lie in the read; a read that ends inside them may differ in proportion. Reads further from every allele get no allele. Raising it (for example to 0.9, one difference per ten bases) saves time on plates with many reads that belong to no gene of the database. |
| `-g`, `--gene` | none | Preset for `V`, `D` or `J`. |
| `-G`, `--show-presets` | | Print the presets and stop. |

#### The built-in aligner

Reads are assigned by the aligner that is part of immunediscover. It is
made for this question: it lays the allele, with its recorded
surroundings, from the first to the last base on the place in the read
where it fits with the fewest differences. A difference at the very end
of an allele is therefore counted, and the sequence is reported at full
length. It needs no installation and gives the same result on every
computer, with any number of threads. It shows its progress, the reads
handled per second and the time left while it runs, and the total time
at the end. Its assignments are not stored: every run aligns again.
[The built-in aligner](nearest.md) describes how it works.

The built-in aligner gives every read to the nearest allele (fewest
differences per base). A read that holds an allele with its surroundings
unchanged is recognised at once; every other read is compared with the
alleles it shares stretches of bases with. A read is left without an
allele when it differs from every allele in more than three of ten
bases (`--min-identity`), or when it resembles none enough to be
compared at all. What is reported is decided afterwards, by
`--max-distance` and the other thresholds.

`--min-identity` sets how far a read is followed:

```
immunediscover discover alleles demux.tsv.gz IGHV.fasta novel.tsv -g V --min-identity 0.9
```

With 0.9 a read more than one difference in ten bases away from every
allele (counted over the allele and its recorded surroundings) gets no
allele. Keep it well below what `--max-distance` asks for: with the V
preset (14 differences in an allele of about 300 bases, plus differences
in the 40 bases around it) 0.9 leaves room; 0.97 would not.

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
difference is missed, and a read whose match stops early is cut where
the match stops. This matters most when few or no surrounding bases are
recorded (`--flank-before 0 --flank-after 0`) and for short genes. For
new analyses use the built-in aligner. Everything else on this page
holds for both: the flanks, what a sequence is, and what is left out.

How far the two differ, measured on the example plate of the web app
(43,891 reads, BLAST 2.16): the V tables are the same in every cell. The
D tables have the same 867 rows; BLAST gives 18 reads fewer to an allele
than the built-in aligner, so that 16 rows count one read fewer. A plain
search for the bases of the allele in the reads finds the number the
built-in aligner reports in each of the 16.

BLAST+ 2.15 to 2.17 must be installed
([what else is needed](install.md#what-else-is-needed)); its assignments
are stored in the work folder and reused by later runs.

## Reads with a sequencing error

Reads are counted together when they show the same sequence. A read
with one error in the flanks shows the sequence all the same, and counts
for it ([two levels of counting](#two-levels-of-counting)). A read with
an error in the allele itself shows another sequence and is counted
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
| Sequences reported | Those reported without the option, and those that reach the thresholds only with their reads given back. A sequence can newly pass `--min-count`; it must still pass `--min-ratio`. A sequence whose reads pass the thresholds as they are is kept also where the reads given back to another allele of its gene put it below a ratio; the run says how many rows were kept for that reason. |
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
| `well`, `donor`, `gene`, `allele_name`, `nearest_allele`, `sequence`, `db_distance` | [Identity](columns.md#identity). **`allele_name` is the column to look at first**: a database name, or `<nearest allele>_S<digits>` for a sequence that is not in the database. `sequence` is what to export as a new allele; `db_distance` 0 means a known allele. `nearest_allele`, `gene` and `db_distance` describe the sequence without its flanks (step 5): a sequence that is a piece of a known allele is a sequence of its own, with the bases it lacks counted in `db_distance`. |
| `count`, `ratio`, `full_count`, `full_ratio`, `flank_index` | [Counts](columns.md#counts). `count` are the reads of the sequence in any surroundings, `full_count` those in the surroundings of this row. Only `flank_index` 1 appears unless `--flank-variants` is raised. |
| `absorbed_reads`, `absorbed_sequences` | With `--absorb-errors` only: of the reads in `count`, those that show the sequence with one further difference, and the number of different such read sequences. `count` minus `absorbed` are the reads that show the sequence as it is. |
| `sequence_with_flanks` | The sequence with its surroundings, as found in the reads. |
| `differences_with_flanks` | Differences between `sequence_with_flanks` and the sequence the reads were matched to: an allele with its recorded surroundings. That allele is usually, but not always, `nearest_allele`: of the alleles of one gene, the flanks have a say in the match and none in the name. |
| `db_length` | Length of the database allele. |
| `relative_length` | Length of `sequence` relative to `db_length` (`--min-relative-length`). |
| `gene_count`, `donor_count`, `allele_share_of_gene`, … | [The plate](columns.md#the-plate), over the sequences reported. |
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

| allele_name | donor | full_count | expected_errors_median | |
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
| `<output>.unfiltered.tsv.gz` | With `--write-unfiltered`: all sequences that can be reported (step 6), before the thresholds on the reads. |
| `<work-dir>/alleles/<key>/<alleles>.flanks.tsv` | The sequences that were searched: every allele with its flanks, how many reads show them and how they were found ([how the flanks are found](#how-the-flanks-are-found)). The messages of the run give the path. |
| `<output>.absorbed.tsv.gz` | With `--absorb-errors`: every group of reads that was counted with a sequence one difference away, with the donor, the sequence it went to (`sequence`, `sequence_with_flanks`, `exact_reads`), the reads (`read_sequence`, `reads`), the difference (`change`: `A>G`, `-A` for a base the reads lack, `+A` for one they have in addition) and its place (`position` in the sequence, empty when it lies in the flanks; `position_with_flanks`). |
| `immunediscover.log` | Every run: the command, the settings in effect, every message and how the run ended, appended in the folder the command was run from ([the log](commands.md#the-log-of-what-was-run)). |

The `.flank-split`, `.unfiltered` and `.absorbed` tables belong to the
result: they are listed in its record, a result of which one is gone is
not already there, and a later run of the same result that does not
write one of them removes the one the earlier run wrote
([when the results are put in place](commands.md#when-the-results-are-put-in-place)).
The files of the work folder are no part of the result.

## From the table to a list of new alleles

```
# the sequences that are not in the database, one FASTA record per sequence
immunediscover table to-fasta novel.tsv.gz novel.fasta \
    --not-in IGHV.fasta --min-donors 2
```

`--min-donors 2` keeps sequences found in at least two donors. Before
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

**A database from another species, or one that lacks the alleles of my
donors.** No read contains a database allele unchanged. The flanks are
then learned from the reads nearest to the alleles (way 3 of
[how the flanks are found](#how-the-flanks-are-found)), with up to one
difference per 20 bases of the allele; the messages say for how many
alleles. If the alleles are further from your reads than that, raise
`--flank-max-distance`. It goes up to one difference in 10 bases of the
allele (29 for an allele of 296 bases) and never beyond what chance
allows. Reads further from every allele of their gene are not looked
for: the gene then takes the flanks of another gene, its reads are
matched but their flanks cannot be cut off, and the run names the
alleles this happens to. Such a gene needs a database that is nearer to
your donors.

For a short gene the same shows differently. The reads of a D gene do
not fit the flanks of another gene at all, so they are matched to
nothing and no later message can name them: a new allele of a D gene
that none of your donors carries in a known form is found by default
only if it differs from a known allele in one base (and for a gene
under 22 bases not at all). The genes this can happen to are those
listed where the run says how the alleles came by their flanks ("genes
of which no read shows an allele ... take the flanks of another gene").
If a D gene of your plate is in that list, run again with
`--flank-max-distance 3`: reads with up to three differences then teach
the flanks, as far as chance allows at the length of the gene.

**"Reads hold alleles unchanged, but do not agree on the bases beside
them".** An allele gets flanks of its own only if at least 3 of the
reads that show it show the same bases beside it. Reads that were cut to
the gene before they came here show none, and reads in which every
molecule has other bases beside the gene (a random stretch between the
primer and the gene, on both sides) show no two alike. The run names
the alleles this is so for, with the number of their reads.

- If it is so for every allele, nothing can be searched with flanks and
  the run stops and says so before any read is assigned. Search the
  alleles as they are: `--flank-before 0 --flank-after 0 --min-edge 0`
  (see "Runs without flanks" under
  [How the flanks are found](#how-the-flanks-are-found), also for what
  such a run does not see). V and J genes are long enough to be told from
  chance this way. D
  alleles are short and lie in reads by chance without their flanks
  (those under 15 bases are then not searched at all), so D genes need
  reads that reach beyond the gene.
- If it is so for some genes only, those genes take the flanks of the
  nearest allele of another gene. Their reads are matched, but the
  flanks do not fit them and cannot be cut off, so the genes are missing
  from the result; the run names the alleles again where it says how
  many flanks could not be cut off. Search these alleles in a run of
  their own, with a database of them alone and
  `--flank-before 0 --flank-after 0 --min-edge 0`.
- If the bases beside the gene are the same in every read on one side
  only, nothing needs to be done: the flank of that side is used.

**"alleles are not searched".** The run names alleles it could not
search. Either the reads gave them no flanks (no read shows them or
anything like them, or fewer than 3 reads agree on the bases beside
them) and no other allele could lend them any, or
`--no-borrowed-flanks` was given, or they are too short to be told from
chance with the flanks the reads show. The table of flanks
(`<alleles>.flanks.tsv` in the work folder) lists what was searched and
why.

**The second run is not faster / uses old results.** The cache is in
`--work-dir`. The sequences that are searched and the table of their
flanks are stored there, and with `--assign-with blast` the BLAST
results; the built-in aligner assigns the reads again in every run. What
is stored is reused only when the reads, the alleles, the pseudogenes
and the settings of the flanks are unchanged. The alleles and the
pseudogenes are compared by their names and sequences, the reads by
what their file holds (its MD5 checksum and its size, the same two the
record of a run keeps): a file with other reads is never taken for the
same, whatever its name, size and time, and the same reads under
another name are. What another version of the program stored is not
used. The same checksum is kept of every stored file: one that was cut
short or changed since it was written is named in a warning and made
anew. A run that reuses the stored flanks says again what
the run that learned them said about them, warnings included.
`--ignore-cache` works everything out again.

**"blastn: the program was not found".** BLAST is used only with
`--assign-with blast`. Leave the option out, or install BLAST+ (see
[Installing](install.md#what-else-is-needed)).

**"Another discover alleles run is working on the same reads and
database".** Every combination of reads, database and pseudogenes has its
own folder of intermediate files, and one run uses it at a time. Runs on
other reads or with another database (V, D and J on the same plate, for
example) can go on side by side. For two runs on the same reads and
database, wait for the first or give the second another `--work-dir`. If
the message appears although no run is active (on a disk that knows no
[locks](commands.md#one-run-at-a-time-on-a-result), after a run was
killed), delete the `lock` file it names.
