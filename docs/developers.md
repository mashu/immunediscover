# For developers

Notes on the code, on the rules it is written by, and on the self-check
against held-out alleles. Nothing here is needed to use the program.

## History

immunediscover started as a Rust port of
[immunediscover.jl](https://github.com/mashu/immunediscover.jl) (commit
`b89d5cc`). Up to 0.5.0 it kept the command line and the file formats of
the Julia tool; since then commands, options and columns are named after
what they do. Since 0.12.0 nothing in it is the way it is because the
Julia tool, or any other program, does it that way
([Design rules](#layout): no fault is kept).

- **0.1.0** was the port: its outputs were held against those of the
  Julia tool file by file (148 of 163 byte-identical, the rest
  explained).
- **0.2.0** fixed the faults of the Julia tool that were found during
  the port.
- **0.3.0** made read counts mean the same thing in every command:
  `full_count`, `count`, `full_ratio`, `ratio`, `flank_index` and `--flank-variants`
  behave identically in `search exact` and `discover alleles`; added
  `--flank-max-distance`.
- **0.4.0**: alleles without reads take the context of their gene;
  `search bwa` (now `search genome`) ignores letter case;
  `--reference-genes` ratios are empty where the reference is absent.
- **0.5.0**: evidence columns in `discover alleles`; this guide; releases
  with binaries for Linux and macOS and an installer.
- **0.6.0** (not released on its own): a built-in aligner (`align`, and as
  an option of discovery); `search genome` in place of `search bwa`;
  errors that say what is wrong with an input; commands and options named
  after what they do (`discover alleles`, `discover dgenes`, …).
- **0.7.0**: the built-in aligner assigns the reads by default, BLAST is
  the legacy choice; `preprocess merge-pairs`; `preprocess demultiplex`
  keeps the reads it could not assign, reads FASTA, and records the
  expected errors of every read, which the allele tables carry along; a
  log of every run, colour and charts in the terminal; the columns the
  result tables share are computed in one place and have one name
  everywhere ([Columns of the result tables](columns.md)); `search
  heptamer` reports per donor.
- **0.8.0**: the [web app](web-app.md): the program in a browser tab,
  with the plate, summaries of every step, where a new sequence differs
  from the database, and alleles carried together along the locus;
  `analyze cooccurrence` writes its pairs to a file named on the command
  line (before: a name derived from its input), with the donors of each
  allele, the number of shared donors expected by chance and a q-value;
  the warning about flanks names the alleles and the end that failed;
  long stretches of work end with the number of threads they ran on;
  the reads of a plate are no longer held in memory ([Memory](#memory)),
  and `preprocess demultiplex` writes its table as blocked gzip with an
  index beside it.
- **0.9.0**: `analyze chimera` says of every reported sequence whether
  it is a chimera made while the DNA was amplified: one answer, from
  the two sequences it could be joined from, the donors that have it,
  its reads beside theirs, and the probability its bases give (a port
  of the model of CHMMera; `--error-rate-from-plate` measures the error
  rate on the plate); `discover alleles` calls such a sequence a `join
  of two`, which is how it is built, not what it is; `search genome`
  locates candidates on GRCh38, T2T-CHM13 or GRCh37 without a download,
  from stretches of the genome fetched from UCSC, and writes chromosome,
  position and differences as columns; `preprocess demultiplex` finds
  out whether the reads carry an array index (`--forward-array-index`),
  reads several files of one plate into one table (`--more-reads`),
  writes the two indices of every well beside its counts, and keeps the
  place of a row of the sheet without indices; `preprocess merge-pairs`
  writes what became of the pairs and the qualities of the merged reads
  as tables, and says which options decide when many pairs differ too
  much; `discover dgenes` tells a D gene by its bases, not by its
  signals, and reports log-odds of the signals in place of a confidence
  that was always 1; columns and options are named after what they
  measure ([Columns of the result tables](columns.md)); messages name
  no donor. In the web app: the KIARVA alleles of human IGH come with
  the page; FR and CDR regions without gaps; the model of D genes drawn
  as it was estimated; where a sequence lies on the plate, with the
  indices of its wells; the steps "Chimeras" and "Locate on the genome";
  steps ticked to be run in a row; a name of the plate for the files;
  the quality of the merged reads along the read.
- **0.10.0**: what the web app shows is computed by the program, once:
  `db_differences` and `named_after_differences` say where a sequence
  differs from its nearest allele and from the allele that one is named
  after; `analyze chimera` writes where the join lies and how the
  sequence differs from the two it could be joined from; `analyze
  cooccurrence` names the groups in its table of pairs and has
  `--max-q-value`; `fasta regions` writes the FR and CDR regions of V
  alleles. A command that writes a result keeps a record of the run
  beside it, with a checksum of every file read and written, and
  computes nothing when the result is already there (`--again` computes
  anew). The web app keeps every analysis on the computer and opens the
  last one again. `table left-join` and `outer-join` keep the order of
  the left table; `table exclude` says for every sequence it removes
  whether the names agree; `search exact --adjust-rss-side` stops when
  the options it needs are missing. Code that nothing used is gone, no
  module uses a module that uses it, and the share of the program the
  tests run is measured on every push.
- **0.11.0**: `immunediscover serve` opens the web app from the
  installed program, without the internet and in the version of the
  program; with `--workdir` the analyses are kept in a folder of the
  computer that serves the page, where every browser that opens the page
  finds them, each file up to 500 MB, and the page shows with an orange
  lock that its files go to the server. `analyze haplotypes` takes the place of `analyze
  cooccurrence`: the haplotypes of a run of genes, the blocks of alleles
  that are inherited together and how well each is supported, with the
  order of the genes along the locus from a file (`--gene-order`).
  `search exact` marks donors that may hold reads of another well, and
  `analyze chimera --indices` names the wells the reads of a row could
  have come from. `preprocess merge-pairs` limits a pair by the share of
  its overlap on which the two reads agree (`--min-identity`, 0.9) and by
  the number of differing bases only when `--max-differences` is given.
  It writes the expected errors, the overlap and the differing bases
  into the name of every merged read (`--plain-names` leaves the names),
  and beside the result the tables that say how the two reads of the
  pairs agree, with sampled pairs base by base. `preprocess demultiplex`
  says for every well how sure its reads are and how their pairs
  differed. In the web app, donors and alleles can be excluded at any
  step, a step that lets fewer than half of the reads through is shown
  as failed, and the summary of merging shows the two reads along their
  length, the limits with what each would keep, and why pairs were left
  out.

- **0.12.0**: a review of the whole program for faults that change
  results, and their repair. No behaviour is kept because the program
  it was taken from has it. What changed, by command:
    - **Every command.** A database allele is named by the first word
      of its header, or, where that word is made of fields separated by
      `|` (the headers of IMGT/GENE-DB), by its field `GENE*ALLELE`
      (`io::fasta::allele_name_of`; with the first word for a name,
      every allele of such a file was a gene of its own). Its sequence
      is in upper case; a name that stands for two
      sequences is refused. Donors, read names and bases are text
      (`007` stays `007`). A read counts once: a row of a reads table
      that repeats an earlier row (name, well, donor and bases) is that
      read written again and is left out; two different reads under one
      name are refused, because leaving one out would lose reads of a
      donor; and a row without its well, donor, name or bases is
      refused, in every command alike. An empty cell stays empty: no command turns it into
      the word `missing`, and `analyze` refuses a row without its donor
      or its allele. A table cut off between two blocks is refused. Results are written under
      `<name>.part` and renamed when complete. One name `_S<digits>`
      stands for one sequence.
    - **Counts** (`search exact`, `discover alleles`). A read in which
      one base beside a sequence was read differently counts with the
      version of the neighbouring bases it comes from (`full_count`,
      `columns/flank_versions.rs`): a sequence with reads enough no
      longer fails `--min-full-count` for sequencing errors beside it.
      A read in which a base beside the sequence was not read (`N`)
      counts with the version it agrees with wherever it was read,
      however many such reads there are, in `search heptamer` too: a
      cycle that failed made a row with `CACNGTG` for a heptamer.
      On a simulated plate of 40 donors that was the reason for 12 of
      the 18 true alleles `discover alleles` did not report. `search
      exact` names the alleles that pass `--min-count` and are not
      reported for want of a version with reads enough. Versions with
      the same reads stand in one order, whatever the order of the
      reads. In `db_differences`, bases added or lost in one piece are
      one difference.
    - **`discover alleles`.** No allele is searched without flanks
      unless that is asked for: an allele that no read holds unchanged
      takes the flanks of its gene, of the reads nearest to it (within
      what chance allows at its length) or of its nearest relative
      ([Flanks](#flanks-in-discover-alleles)). Reads near an allele
      are looked for with at most one difference in 10 bases of the
      allele, whatever `--flank-max-distance` says: with more, the
      search took 238 s on the example plate where it takes a second.
      The run says when it holds the number given to less, and when
      flanks cannot be cut off it names the alleles that have the
      flanks of another gene, with what helps. Reads that hold an
      allele but agree on no bases beside it (reads cut to the gene,
      or a random stretch on both sides) give it no flanks; the run
      names such alleles and says that a run without flanks searches
      them, instead of saying that no read shows them. Flanks may
      vary: the reads of an allele are sorted into versions
      (`--max-flank-variation`, `--min-flank-share`). A match that
      chance alone could give is left out. What a sequence is follows
      from its bases alone, not from the flanks its reads were matched
      with; rows that cannot be reported are removed before the reads
      are counted, so `ratio` compares sequences of the gene only.
      `--partial-as-novel` is gone: a piece of an allele is a sequence
      of its own. `--keep-untrimmed` only adds rows: what it keeps is
      written under the sequences and is neither counted nor compared
      with, so the rows of the sequences are the same with and without
      it. The search database and the table of its flanks are stored
      under one key that covers reads, alleles, pseudogenes and
      settings. The genes that take the flanks of another gene are
      named where the flanks are learned, with how far their reads were
      looked for: the reads of a short gene fit no other gene's flanks,
      are matched to nothing, and no later message could name the gene.
    - **The built-in aligner** (`search nearest`, `discover alleles`).
      A subject lies on a read where it has the fewest differences;
      the affine score only chooses among such alignments
      ([The built-in aligner](#the-built-in-aligner)). Subjects under
      64 bases are compared on every diagonal, so that a D or J allele
      is found however its differences are spread. `--min-identity` is
      a share of the bases that lie in the read, worked out without
      rounding faults. A base that was not read (`N`) agrees with
      nothing. A match that chance alone could give is no match,
      whatever the settings: `search nearest` does not search a
      sequence of fewer than 15 bases and names it.
    - **`search exact`.** At one place of a read the longest allele
      counts, of alleles that lie one inside the other and of alleles
      that overlap; alleles with one sequence are counted once;
      `--gene-prefix` has no default; the plate columns are those of
      the rows reported; `--read-border` also holds for the signal.
    - **`search heptamer`, `discover dgenes`.** A sequence is named by
      its bases; an allele is never cut short; the order of the reads
      decides nothing.
    - **`search genome`.** The share of differences is exact, the
      alignment written out has the number of differences reported,
      and chromosomes are read from the names of any genome.
    - **Evidence, `analyze`.** A well is measured, a donor is counted
      once however many wells hold it; `copies` is not doubled where
      the database lacks the common allele of a gene; a few stray reads
      give no copies. `analyze genotype` takes every sequence of a
      donor once; `frequency` in `analyze haplotypes` is chromosomes
      over twice the donors; the order of the immunoglobulin genes is
      that of the IMGT tables. Which end of the locus the genes are
      listed from (`--gene-order`) decides nothing in `analyze
      haplotypes`: every run of genes is worked out from both of its
      ends and the shorter description counts, and the search runs from
      the end gene whose name comes first. Before, a run was built from
      the first gene of the list only, and on the example plate the
      list turned around gave other stretches (8 of the 10 genes in
      stretches where the names give 9) and 17 haplotypes that only one
      of the two runs had.
    - **`preprocess`.** A pair of reads is merged where exactly one
      overlap keeps the limits; pairs that fit in more than one way are
      left out and counted. An overlap that keeps the limits is seen
      also when it holds no stretch of 16 bases (16 to 18 bases with
      one differing base near an end; such pairs had "no overlap
      found", or were merged in another way that a repeat offered).
      Indices of the sheet are bases, not
      patterns; a blank line of the sheet keeps its well.
    - **`table`, `fasta`.** Cells are passed on as they are written;
      no command writes over a table it reads; `table to-fasta` writes
      one record per sequence and has `--not-in`; `fasta merge` refuses
      one name for two sequences. A line that repeats the header line
      (tables joined with `cat`) is no row; `table left-join` says
      which column of the second table it gave another name.
    - **Every command.** The log (`--log`) is none of the files a run
      reads or writes: a log named like an input was added to that
      file, and a log named like a table the command writes was lost
      under it. A run that stops after it has begun to write over an
      earlier result leaves nothing of that result: its index, the
      tables beside it and its record went on lying beside no result.
    - **`ki-check`** takes a held-out allele for found when a row shows
      its sequence, whatever the row is called.

- **0.13.0**: a second review, of faults and of the design, and their
  repair. What a user sees that differs from 0.12.0, by command:
    - **Every command: what a run leaves.** Every file of a result is
      written as `<name>.part` and put in place only when the whole run
      has ended well ([when the results are put in
      place](commands.md#when-the-results-are-put-in-place)). A run that
      is refused or stops removes its own `.part` files and the empty
      folders it made, and nothing else: in 0.12.0 it could remove an
      intact earlier result, its own input (the reads of a plate) or any
      file whose name began with the name of the result. A file is
      removed only when the trusted record of the earlier run lists it as
      written, the new run did not write it again, and it still holds the
      bytes of that record. The record names the build (`--version`:
      `immunediscover <version> (Rust), build <fingerprint>`), so a result
      of another build with the same version number is computed anew; it
      lists only the files the command wrote, the table of the wells
      among them; and a run that reads standard input, or whose input
      changed while it worked, is never taken as already done.
    - **Every command: the log and the command line.** A `--log` that
      names an input, a result, the record or a `.part` file is refused
      before any work, and no log file is left behind. A command whose
      output is read no further (`| head`) ends quietly, and its log says
      so. Settings that contradict each other are a wrong command line
      (status 2). The help and the hints name the program as it was
      started (`immunediscover-rs`), colour goes only to a terminal, and
      the installer never replaces another program of the same name and
      installs only what the checksums of the release vouch for.
      Messages are sentences in one voice that name the file, the line
      and what helps.
    - **Every command: one run at a time on a result.** A run holds the
      lock of every result it writes (`exact.tsv.gz.lock`, the number
      of its process) from before it looks at anything until it ends,
      however it ends. A second run on the same result is refused before
      it reads, removes or writes anything, with the number of the other
      process. In 0.12.0 two runs at once wrote the same `.part` files,
      and one that failed removed the record and files of the other: a
      table of one run with the index of the other, and no record. The
      lock of a killed run is replaced; a file of that name that is no
      lock is left, and the run refused.
    - **Every command: a file of yours under the name of the record.**
      A file at `<result>.run.tsv` that is no record of immunediscover
      (a table of your own) is no longer removed and replaced by the
      record: the run is refused before any work and says to move it.
      A record of 0.12.0 or of another build is a record, and is
      replaced as before.
    - **Every command: what a run removes.** Of the files the earlier
      record lists, a run removes only those of its own result: the
      result, the files named after it, and the files in its folder. A
      file the earlier run wrote under a name of its own
      (`--spill-output spill.tsv`) is left, and named, as it may be the
      result of another run by now. In 0.12.0 a run of one result
      removed a file per donor that the record of another result listed.
    - **`preprocess demultiplex --split`** writes the files per donor
      into a folder of the result, `<output>.split/` (`demux.tsv.split/`),
      beside `<output>.wells.tsv`. It was `<first reads file>_split/`,
      which every result of one plate shared: a second result replaced
      the files of the first without a word, and the record of the first
      listed checksums its files no longer had.
    - **`serve --workdir`** holds a lock on its folder (`.serve.lock`)
      while it runs: a second server on the folder is refused at its
      start with the number of the process of the first, where in 0.12.0
      it removed the files the first was writing.
    - **`fasta merge`** knows its earlier result from any folder: run
      from another folder it took its own result for a file of the
      user's, because the names in the record were read from the wrong
      folder.
    - **`preprocess demultiplex`** writes the table of the wells as
      `<output>.wells.tsv` (it was `.log`), with every column in every
      row, and it is part of the result. An index sheet whose first line
      is blank is refused with that reason; a row that is another turned
      round and two reads under one name are refused. With `--split`,
      files that an earlier run wrote into the folder are removed only
      as the record allows, and a stopped run removes the folder again
      if it made it and it is empty. `preprocess merge-pairs` counts
      every way of laying the two reads at every accepted setting (some
      overlaps that kept the limits were not found). Limits that two
      unrelated reads keep by chance are refused, so `--min-overlap` is
      never below 6, and the message names the nearest limit that is
      accepted. An unread base is neither a difference nor a shared base.
    - **`table`, `fasta`.** Every line is a row: a row with a cell too
      many or too few is refused with its line, wherever it stands, and
      line numbers count every line. Cells and the names of columns are
      written as they were read, and two columns of one name are refused.
      `table count` lists its groups in the order of their first row,
      `table transform` replaces every match, `table exclude` reads
      sequences in small letters as the same sequence, and a pattern the
      engine gives up on stops the command. An empty FASTA file passes
      every step of the workflow, a byte order mark is passed over, a
      file is compressed exactly when its name ends in `.gz`, and a
      record without a sequence or with letters other than A, C, G, T
      and N is refused. `fasta merge` takes the files to merge first and
      the result last, and writes over a file only when it is an earlier
      result of `fasta merge`.
    - **`search exact`.** The spacer of the signal (`--rss`) is 12 or 23
      bases as the reads of each gene show, written to
      `<output>.spacer.tsv`, or as `--spacer-bases` says; 0.12.0 cut
      every V and J signal as if it had 23. `--reference-genes`,
      `--allele-thresholds` and `--gene-thresholds` are checked against
      the database before the reads are read, and the ratio column is
      `gene_count_<gene>_ratio`. A read with a letter that is no base is
      left out with a warning, and a database whose names or sequences
      cannot be read as alleles is refused with its line.
    - **`discover alleles`.** A database entry that is a piece of a
      longer entry of its gene no longer hides a new allele: it is
      searched between the flanks of that entry. `--min-edge` is counted
      from the allele, not from the end of the flanks. A read that holds
      two genes counts for both. A letter that is no base leaves its read
      out on either strand. Stored flanks are used only for the reads
      they were learned from, and what their learning said is said
      again. The tables beside the result belong to its record.
      `--no-evidence` leaves out seven columns, as the help names them.
      `copies` comes from every well and donor of the plate, no longer
      from one donor: a well with too few reads has no `copies` and no
      `evidence`, and a run with reads of fewer than 3 genes leaves
      `copies`, `evidence` and `segregates` empty, each with a warning
      that says why, instead of a wrong number.
      `evidence` no longer turns on how many reads the allele beside it
      drew.
    - **`search nearest`, `search genome`, the built-in aligner.** A
      subject is laid on a read at the exact least cost: in 0.12.0 a read
      that lacked a stretch of 13 bases or more near the start of an
      allele was counted with too many differences. An unread base (N)
      costs nothing. Where the read ends inside a subject, the missing end
      is bases beyond the read, and the coverage shows it. `--region`
      beyond the end of its record and a damaged `.2bit` file are
      refused with a message. The price is time: `discover alleles -g V`
      takes about twice as long on the example plate (about 5.5 s where
      0.12.0 took 2 to 3.5 s), with the same table.
    - **`analyze haplotypes`.** Limits are judged on the numbers as
      written (a haplotype written as on 4.0 chromosomes is on four), the
      names and order of the donors decide nothing, and every fit runs
      until it has settled; a stretch that does not is marked
      `stretch_settled` `false`, with a warning. `frequency` is the
      written chromosomes over twice the donors. On the example plate
      some numbers of stretch 2 changed and `pairs.tsv` lists pairs with
      "no allele". The fit takes longer: a simulated cohort of 96 donors
      and 40 genes takes about 92 s where 0.12.0 took about 6 s.
    - **`analyze genotype`** writes `novel_1` and `novel_2` only with
      `--novel-fasta`, and `novel_2` is empty where `allele_2` is; every
      allele that is not called is among `other_alleles`. **`analyze
      chimera`** answers `unclear` for a sequence one base from one of
      its two, refuses a `count` that is not a whole number, and an N in
      a reference says nothing. **`discover dgenes`** stops with an error
      that names the most reads a known allele has when it cannot learn,
      writes a table with its header when it finds nothing, and counts
      reads with an unread base in a signal.
    - **The web page.** Published as a static copy, the page, its code
      and the program lie under an address that changes with the page
      (`page-<checksum>/`), so a browser never mixes two versions; a tab
      left open across an update, on the web or from `serve`, says so
      and starts no step until it is reloaded. The page holds itself to a
      `Content-Security-Policy`, which `serve` also sends. A blank line in the
      index sheet keeps every later donor on its well, spill-over from a
      donor in two wells points at the right well, the column "Protein"
      names only changes the codons have, an analysis is kept after "Find
      new alleles", and a second tab on one analysis is told instead of
      mixing it. The server reads a request whole or refuses it, answers
      only to its own names and limits its connections.

- **0.14.0**: a third review of the whole program, of its method first:
  what each command concludes was held against made-up plates and
  donors whose truth is known. What changed, by command:
    - **Every command: the files of a run.** The lock of a result is a
      lock of the operating system and ends with the process that holds
      it, however it ends. The number of a process, by which 0.13.0
      told a lock that was left behind, says nothing in a container or
      on a shared disk, and two runs could both take one over. A result
      named by a link has the lock and the record of the file the link
      leads to. A run that is killed while it puts its files in place
      leaves a record that says so, and the next run makes it good.
      `search heptamer` asks whether its result is there with the
      heptamers it uses: a `heptamers.json` put into the folder, or
      taken out of it, makes another result. `fasta merge` and `table
      to-fasta` ask the names of all records, also of those not written
      because their sequence goes by another name: one name for two
      sequences passed when it came in that way.
    - **`preprocess demultiplex`** reads blocked gzip without the empty
      block at its end (bcl2fastq writes it so), with a warning, and the
      index sheet with commas that the guide promises. A well without
      reads has its row in the table of the wells and is named, and so
      is a row of the sheet whose reverse index is its forward index
      read from the other end.
    - **`search exact`.** The limits against the plate hold the share of
      an allele in the reads of its donor against the usual share.
      Before, they held its reads against the usual reads: in a well
      with a tenth of the usual depth one of two alleles fell below the
      limit, and a heterozygous donor was reported as homozygous. The
      two columns `allele_to_cross_case_median_ratio` and
      `gene_to_cross_case_median_ratio` hold these shares now. How many
      reads a well has is a question of its own: with less than a
      twentieth of the usual reads (`--min-case-median-ratio`, column
      `case_to_cross_case_median_ratio`) nothing of the well is
      reported, and it is named.
    - **`discover alleles`.** One rule says where a gene ends
      (`junction/`): it goes on for as long as the database, the reads
      or the read that is cut show that it does. A new allele that holds
      a known one whole and has a base more was reported as the known
      one, because the base was learned as part of the flank. A base
      more or fewer at the first base of an allele was hidden, while the
      same change at its last base was reported; both ends are now cut
      by one rule. A gene whose reads show two ends is named, with
      the choice and what decided it. Where a changed base of the flank
      stands right beside the gene, the read is the same as that of a
      longer allele: it is reported as one, more often than before.
      Whether two flanks are one no longer depends on which is named
      first. A short allele that is rare on the plate is learned from
      the donors that carry it. The band in which an allele is aligned
      follows from the differences that are looked for, so that an
      allele that lacks 25 bases or more is found with `--max-distance`
      set to it. `--absorb-errors` loses no sequence that is reported
      without it. A file of the work folder is used again only while it
      holds what this build wrote; a damaged one is named and made anew.
    - **`discover dgenes`.** The model of the signals counts every
      known gene once. It counted a gene for every donor who carries it,
      so that on a large plate a base that no known gene has at its
      place was all but impossible, and a new gene with four of them was
      found on a plate of two donors and missed on one of forty. A
      sequence more than three bases from every known allele is held
      against the reads of its own gene; beside a known gene with five
      times its reads it fell below `--min-ratio`. Lengths that are not
      given have room for the shortest and the longest allele of the
      database: the first two D genes of the T cell receptor delta chain
      were never found.
    - **`analyze chimera`.** Of the pairs a sequence could be joined
      from, the one whose rarer sequence has the most reads is taken.
      The one with the longest shared stretch was, so that two chimeras
      of the same alleles could stand in for each other's parents, and
      were said to be none. A donor with a few reads of a chimera and
      without the two it was made from no longer shows by itself that
      the sequence exists on its own: another well can have given it
      these reads. With the index sheet that is looked up; without it
      the answer is `unclear` where it was `no`.
    - **`analyze haplotypes`.** One measure decides everything, the
      probability of the cohort: what a donor carries, which readings
      are followed and where a stretch ends. A rule beside the model
      took one chromosome from every haplotype, so that one only a
      single donor could have weighed nothing: a donor with a haplotype
      of its own was read as one with common haplotypes and many missed
      alleles, with a probability of 1.000. Of the donors said to be
      sure in simulated cohorts of 96 donors and 14 genes, 81 in 100
      were right; now 92 are, and half as many are said to be sure. Two
      alleles of one gene in the same donors are held against
      chromosomes that are paired at random, and donors in whom the gene
      was not found are left out; a gene that had failed in some wells
      made ordinary alleles look tied together. `stretch_settled` says
      whether four samples begun apart agree.
    - **Possible spill-over** (`search exact`). Every well is held
      against every other: how many times likelier is what it shows with
      reads of that well than without? Before, a well was marked when it
      had far more alleles with few reads than the others. Where many
      wells had received reads this was what is usual, and of 45 such
      wells hardly one was marked; where indices hop, wells that had
      received nothing from any one well were marked. On the same
      made-up plates six in ten of the 45 are marked now, and none of
      47,000 wells that had received nothing. The column
      `donor_spill_log10_ratio` takes the place of
      `plate_alleles_few_reads_limit`; the page opens older results and
      says that their marks are of the older rule.
    - **Evidence.** A gene that more than a third of the chromosomes
      lack is held once by most who hold it, and that level was taken
      for two copies: one copy was written as 1.8 to 2.0. The donors
      tell the two cases apart by the proportions in which they hold
      none, one and two (`evidence/chromosomes.rs`); on the same made-up
      plates one copy is now written as 0.98 to 1.04.
    - **`search genome`.** A base that was not read is unknown, not
      equal: the edge of a stretch of N was a near place for any
      sequence that shares ten bases with what stands before it, and
      new alleles were discarded for it. The columns `genome_unread` and
      `genome_other_unread` say how much is unknown. A record that
      `--header-pattern` leaves out no longer counts as another
      chromosome.
    - **`search heptamer`.** A heptamer ends an allele only within 19
      bases of the end the database has, the length of a heptamer and
      the shorter spacer: one that stood further out by chance was
      taken, and the bases before it were reported as part of a new
      allele. Of two heptamers that share bases the one nearer to the
      list counts. A search that finds nothing writes its tables with
      their columns.
    - **The web page.** What is started in an analysis belongs to it: a
      step, the sorting of excluded rows or the keeping of files could
      end after another analysis was opened, and wrote into that one. An
      analysis is kept as a whole or stays as it was kept before, also
      when the storage is full, a tab is closed halfway or two browsers
      keep it at once. "New analysis" and "Open" ask before anything
      that could not be kept is lost. A step whose rows could not be
      sorted by what is excluded passes nothing on; it passed all of
      them on before, the excluded donors too.
    - **`serve --workdir`.** Two browsers that keep one analysis at the
      same moment no longer write over each other: a file is given with
      a tag of its content, and a write that names the file it replaces
      is refused with 412 when another lies there. Deleting an analysis
      while a file of it arrives removes it at once and as a whole; it
      ended with an error and left a part of it.
    - Rust 1.89 is needed, for the lock of the standard library.

The evidence columns of `discover alleles` are not in immunediscover.jl;
`--no-evidence` writes the table without them.
- **0.15.0**: the review of 0.14.0 by the same means: every step held
  against made-up plates whose truth is known, and against itself (reads
  in another order, split over files, read from the other strand). What
  changed, by command:
    - **`discover dgenes`.** The spacers of the signals may be 12 or 23
      bases long, on each side as the reads of the known genes show
      (`hsmm/signals.rs`), and a warning says when they show neither. They
      were 12 on both sides, so that behind the
      D genes of the T cell receptor beta and delta chains, where 23
      stand, the signal was sought in the wrong place. The bases of a
      read beside the row of signals and gene count as random ones: they
      counted for nothing, which favoured short genes, and long ones were
      reported as a piece of themselves. A tenth of an example is added
      for a base no known gene has, not a hundredth. And each of the two
      signals must fit a read better than random bases do, not only both
      together. Of real D genes left out of the database one at a time,
      with signals that vary, 25 of 27 are found (19 before), and no
      known gene is lost or cut (94 and 70 times before).
    - **`discover alleles`.** The flank may begin inside an entry
      ([where a gene ends](discover-alleles.md#where-a-gene-ends)): a new
      allele without the last base of the known one was reported as the
      known one where the flank supplies that base. An allele of the
      database with an `N` was not looked at as the nearest of a sequence;
      now it is, by the bases that were read, and a sequence that agrees
      with it there is named in a warning. A gene of which such an entry
      is the only one was not found at all: the piece of the entry with
      the `N` is in no read, and that counted as a difference. Where no
      other gene tells which of two places is the end of a gene, the end
      is taken that more of its alleles in the database show, before the
      number of reads is asked. A new allele that is a base longer than a
      known one and more common on the plate was reported as the known
      one, and the known one as a new allele a base short.
    - **`analyze genotype`** has a third answer, `undecided`: with few
      reads a second allele can be missed, and a donor with 5 reads of
      one allele was called homozygous. The column `second_missed` holds
      the probability of missing it, `--max-missed` the limit.
    - **`analyze chimera`.** The error rate of the plate is measured
      without the sequences that could be two others joined: chimeras of
      two alleles that are nearly alike were counted as copying errors,
      and a rate of 0.001 was measured as 0.02 to 0.03. An index sheet of
      another plate is refused.
    - **`analyze haplotypes`.** Donors in whom no gene of a locus was
      found are left out of that locus. In a table of two plates, one for
      each of two loci, every donor counted as one who lacks all genes of
      the other.
    - **`search exact`.** What is usual for a gene or an allele is asked
      of the donors that have it (`stats/held.rs`,
      [the donors that have it](columns.md#the-plate)).
      Where most donors lack a gene, the median was that of a few stray
      reads, and the strays passed the limits made against them. A donor
      in two wells counts as one in the chart and in the ratios to the
      reference genes.
    - **Evidence.** Whether nine in ten donors carry a sequence is asked
      of the donors whose wells are deep enough for its gene. Of a gene
      that amplifies poorly, donors in whom a copy could not be told were
      counted as donors without it, and `segregates` was `true` for a
      sequence every donor has.
    - **`preprocess`.** `merge-pairs` names reads that seem to have been
      merged before. Donors of an index sheet that differ only in blanks
      are one donor, and are named.
    - **Tables.** Donors with names like `007` or `1e5` stay apart as
      they are written, where they were read as numbers. `table join`
      keeps two columns apart that a prefix would give one name. A record
      keeps a tab or a line break in the name of a file.
    - **The page.** A step says so when files added by hand stand beside
      its own result. An analysis that is changed in a second tab, or that
      cannot be kept, is neither overwritten nor lost. A file that is
      added under the name of a result does not take its place, and what a
      step shows is what its last run wrote. Tables with several
      versions of the flanks, or a donor in two wells, count every donor
      once.
- **0.16.0**: D genes held against their real surroundings in the genome.
    - **`discover dgenes`.** Genes with nearly the same signals are copies
      of one gene and share one count (`hsmm/training.rs`): counted one by
      one, the largest families decided what a D gene looks like, and
      genes of a family that is not in the database were missed. The usual
      heptamer and nonamer count as one origin more, and the spacers count
      little (`hsmm/scan.rs`). `--min-signal-log-odds` is 1 unless given,
      not 0. Of the 25 human D genes of the heavy chain, with the signals
      they have in the genome, every one is found when it is left out of
      the database, and also when its whole family is (22 of 25 before);
      with six known genes 379 of 380 (364 before)
      ([how well that works](commands.md#what-the-model-is-learned-from)).
    - **`discover alleles`.** A new allele belongs to the gene its reads
      lie in (`alleles/place.rs`). It was put down to the gene of the
      allele nearest to its own bases, which between two genes that differ
      in a base or two can be the other one: a new allele of IGHD1-1 was
      reported as one of IGHD1-20, and `analyze genotype` then called the
      first homozygous and the second heterozygous, both wrongly.
- **0.17.0**: plates of every human locus and of cell lines.
    - **`preprocess demultiplex`.** A read that carries its indices from its
      other end is turned round and given to its donor
      (`demultiplex/fate.rs`). Before, half of a library with fragments in
      both directions was left out with a warning, and nothing could use
      it.
    - **`search exact`.** An allele that has lost a base at the edge of a
      run can lie inside the longer allele it comes from, with a base of
      the heptamer in place of the lost one. The heptamer now says which of
      the two a read shows (`exact/beside.rs`). Before, the longer one was
      counted, against what `discover alleles` had found: on a made-up
      plate of D genes 16 donors who had both alleles were called
      homozygous. An allele that is counted in a donor who has a longer or
      a shorter one that the database lacks is named in a warning
      (`exact/other_end.rs`).
    - **D genes of a few bases.** The gene TRDD1 has 8 bases, and 28 bases
      before it stand 8 that differ from it in one. On a made-up plate with
      an allele of these bases it was reported for every donor whose reads
      reach so far. An allele of fewer than 12 bases now counts only beside
      a recombination signal.
    - **Donors with few genes left.** Which donors have a gene, and which
      only show strays of it, was judged by the share of the gene in the
      reads of the donor. A cell line that has a single D gene left gives it
      every read, and with four such lines on a plate the donors with all D
      genes, at 3 % for this one, were taken for strays: `search exact`
      reported the gene for none of them. The share is now held against
      what a gene gives in the same donor (`columns/plate.rs`).
    - **`analyze genotype`.** The column `copies` says how many copies of
      the gene the donor has: a `homozygous` donor with one lacks the gene
      on a chromosome, or has an allele that was not looked for.
    - **A gene that the database lacks.** `table to-fasta --not-in` names
      the new sequences that do not segregate, and `analyze genotype` the
      genes with two alleles in the same donors more often than one allele
      on each chromosome gives. Before, only a column said so, and the
      genotypes of the gene nearest to the missing one were wrong without
      a word (93 of 1,031 on a made-up plate of D genes that lacks two).
    - **Cell lines.** `analyze genotype` and `analyze haplotypes` warn when
      donors lack the genes next to where segments are joined, as B cell
      lines do (`analyze/joined.rs`), and a
      [page of the guide](cell-lines.md) says what such DNA can and cannot
      tell.
    - **Checks.** `scripts/check-genomic.py` holds the whole program
      against made-up plates of sixteen kinds of genes.
- **0.18.0**: one name for the donor in every table and every option,
  and the faults that were left.
    - **Columns.** The tables called the donor `case` in some columns and
      `donor` in others; it is `donor` everywhere now, in the tables the
      program and the page write and in those they read, the index sheet
      and the table of the reads included: `case` is `donor`,
      `case_count` is `donor_count`, `other_case` is `other_donor`, and
      `case` became `donor` in the columns of the plate
      (`gene_share_of_donor`, `cross_donor_median_count`,
      `donor_to_cross_donor_median_ratio`, …). The whole list is in
      [Names of earlier versions](columns.md#names-of-earlier-versions)
      and in `renamed.rs`.
    - **Options.** `--case-column` is `--donor-column`, `--case-pattern`
      `--donor-pattern`, `--min-cases` `--min-donors` and
      `--min-case-median-ratio` `--min-donor-median-ratio`; `serve
      --workdir` is `serve --work-dir`, as in `discover alleles` and
      `ki-check`. An option of an earlier version is refused with its new
      name; none is taken for the other.
    - **Tables of earlier versions.** A command that needs a column under
      its new name and finds it under the old one stops and says so,
      with how to go on: make the table again, or rename the column in
      its first line (`renamed::column_note`, used by the message of a
      missing column, the check of the files before the work and the
      index sheet). A column that a command reads when it is there is
      looked for in the same way (`Frame::has_column_as_named_now`), so
      that `search nearest` does not take a table of reads of 0.17.0 for
      one without donors. The page reads no table with a column under its
      old name (`renamedNote` in `tables.js`), and has the list from
      docs/columns.md, which `tests/guide.rs` holds to the program's.
      What `discover alleles` stored in its work folder and the record of
      a run are not used by a program built from other sources, so they
      are made anew. The page keeps what was entered in the form of a
      renamed option under its new name (`namedNow` in `keeping.js`).
    - **The same files under other names.** A run whose files are
      named otherwise is the same run: `./plate.fastq` is
      `plate.fastq`, and a command line is compared by the files its
      words name (`record::noting`). A result that is always written
      compressed is named without `.gz` (`io::path::without_gz`), so
      `exact.tsv` and `exact.tsv.gz` are one result with one record,
      and a run under the other name finds it already there. Before,
      it computed everything again, and the other record stayed
      beside a result it might no longer describe.
    - **Locks.** A lock says on its first line that it is a lock of
      immunediscover. A file of the user's under the name of a lock is
      left as it is, even when it holds nothing but the number of a
      process that is gone; before, it was taken for a lock left
      behind and removed. A lock that a killed run of an earlier
      version left holds only a number, and has to be removed by hand
      once: the message says so.
    - **`serve` under a small limit of open files.** It answers as
      many connections at once as its limit of open files leaves room
      for (three files each). Under `ulimit -n 40`, twenty browsers
      that send a file at once are all written, one after the other;
      before, some were answered with an error because no file could
      be opened.

## Building and testing

```
cargo build --release          # target/release/immunediscover
cargo build --release --bin ki-check
cargo test
```

`cargo build --release --features serve` builds the web app into the
program; `scripts/web-app.sh build` has to run before it
([The web app](#the-web-app)).

How much of the program the tests run is measured on every push by the
job `coverage` (`cargo llvm-cov`) and shown by Codecov; to see it on your
own machine:

```
cargo install cargo-llvm-cov
cargo llvm-cov --html          # target/llvm-cov/html/index.html
```

The number is for the Rust sources. The JavaScript of the web app has its
own tests (`node --test web/test/*.test.mjs`), which cover what it computes and not
what it draws.

Rust 1.89 or newer: the job `msrv` of the CI builds and tests with
exactly the version that `rust-version` in `Cargo.toml` states. External
programs, looked up on `PATH` when the corresponding command runs:

| Command | Needs |
|---|---|
| `discover alleles --assign-with blast` (legacy), and its tests | `blastn`, `makeblastdb` (BLAST+ 2.15–2.17) |
| `search genome` with a named genome or an address | `curl` |
| `ki-check --assign-with blast` | same as `discover alleles --assign-with blast` |

## The web app

`web/` holds a page that runs the program in a browser tab: the steps of
the usual work with a form each, a 96-well plate that fills in with the
results, charts, tables and the messages of the program. The program
itself is compiled to WebAssembly and runs on the visitor's computer;
files are read where they are and nothing is sent anywhere.

```
scripts/web-app.sh          # build for the browser, then serve http://localhost:8000/
scripts/web-app.sh test     # build, then run the tests of the app under node
```

The script adds the Rust target `wasm32-wasip1` when it is missing and
writes `web/bin/immunediscover.wasm`, which is not kept in the repository.
The page is served beside this guide, at
[/app/](https://mashu.github.io/immunediscover/app/): the workflow that
builds the guide runs `scripts/web-app.sh copy site/app` after it. The
copy keeps `index.html` and `sw.js` at the top and puts everything else
(code, program, fonts, example and database) in a folder named after a
checksum of every file of the page, `page-<checksum>/`: a new version
has new addresses, so a browser never mixes the files of two versions.
`index.html` names that folder in a note (`<meta
name="immunediscover-page">`). A tab that was open while the page was
updated still has the old one: before it starts a step or loads the
example, and when it is shown again, it fetches the page afresh and
compares the notes (`current.js`); when they differ it says to reload
and starts nothing. No note (`web/` as it is), no answer within three
seconds or no network counts as the same version.
The page finds `bin/`, `example/` and `db/` beside its own folder
(`ofPage` in `js/latest.js`), so `web/` as it is works the same way. What
users are told about it is on [In the browser](web-app.md).
"Load the example plate" on the page runs everything on a made-up plate
(`web/example/`, written by `scripts/make-example-plate.py`): made-up
donors and reads, with alleles of KIARVA from `web/db/kiarva/`.

`immunediscover serve` hands out the same page from the program itself
(`src/serve/`). With the feature `serve`, `build.rs` compresses every
file that `scripts/web-app.sh copy` would copy and builds it into the
program, about 5 MB more; without the feature the command says that the
program has no page. The released programs are built with it: the
release workflow builds the program for the browser once and gives it
to the build of every platform. The server answers `GET` for the files
in its list and nothing else, reads nothing from the disk, and sends the
two headers that the page needs for threads itself, so no service
worker is involved. Every answer also carries the
`Content-Security-Policy` of the page (`POLICY` in `serve/http.rs`: the
policy that `index.html` carries, and `frame-ancestors 'none'`, which a
page cannot say of itself; a test holds the two together),
`X-Content-Type-Options: nosniff` and `Referrer-Policy: no-referrer`. A
page served this way is checked with the server on every load
(`Cache-Control: no-cache` and an `ETag` per file), so it is always the
page of the program that is running. Its note of the version
(`page::VERSION_NOTE`) is the build of the program and a fingerprint of
the files of the page, so a tab that was open while another build was
started tells so, as on the web. The command is left out of the build
for the browser.

With `--work-dir` the server also keeps the analyses (`serve/folder.rs`).
The page stores an analysis through a folder with five operations
(`kept.js`: names, a folder below, read, write, remove); `ServedFolder`
does them against addresses below `workdir/` (`GET` of a folder lists
it, `GET`, `PUT` and `DELETE` of a file read, write and remove it), so
the layout is that of the browser's storage. A sixth, `replace`, writes
the description of an analysis only where it is still the one that was
read (`look`). Every kind of folder has it from `Folder`, which looks
right before it writes and right after; `ServedFolder` leaves it to the
server, which gives a file of up to 4 MB with an `ETag` made from its
content, takes `If-Match` and `If-None-Match` with a `PUT`, answers 412
when something else lies there, and gives the tag of what it wrote. A
server that gives no tag is one of 0.13.0 or before, and is treated as
any other folder. All changes in the folder of the server are made under
one lock (`Folder::changing`): the comparison and the new name of a
file, the folders made for one, and what is taken away. One lock for
every file would not do, since a folder that is deleted holds many; and
none is held for longer than a moment, as a file arrives before and a
deleted folder is removed from the disk after. The server puts a note
into `index.html` (`<meta name="immunediscover-workdir">`) that tells
the page to use it and names the folder. This is the one part of the
server that touches the disk, and two things are checked for every
request. The name must lie inside the folder: every part is a plain
name, no link is followed, and files appear under their name only once
they are whole. And the request must come from the page of this server:
its `Origin` and `Sec-Fetch-Site` must say so, and a server that
listens on this computer alone is addressed by one of its three names,
which keeps out a page of another site that the same browser has open.
There is no password: who can open the page can use the folder. A file
may be 500 MB at most: the page sends no larger one (`LARGEST_SERVED`
in `kept.js`) and the server refuses one (`LARGEST_FILE`), both for
files that were added and for files that a step wrote.

How it hangs together:

- **The program is the command-line program.** It is built for WASI
  (preview 1), a system interface for WebAssembly, and started once per
  command with a command line, exactly as in a terminal. On the example
  plate every table it writes is identical to that of the native program.
  `platform.rs` holds what differs: there are no process numbers, no
  other runs beside this one, and threads only where the page provides
  them.
- **`web/js/wasi.js` is the system the program sees**: files, clock,
  arguments, and somewhere to write messages. Files the user adds stay
  `Blob`s and are read piece by piece when the program asks; what the
  program writes is kept in memory and handed back as `Blob`s.
- **Two builds, one for all cores.** `wasm32-wasip1` gives a program for
  one thread that every browser runs. `wasm32-wasip1-threads` gives one
  whose long steps use all cores: every thread is a worker, and the workers
  share one memory. They are started before the program and wait; when the
  program asks for a thread, a waiting worker is woken through numbers in
  shared memory (`threads.js`), so the program need not wait for a message
  to be delivered. The page tells the program how many threads there are
  (`RAYON_NUM_THREADS`). Threads compute and write messages; files belong
  to the thread that runs the program. The shared memory has one size, just
  under 4 GB (`.cargo/config.toml`): growing it while threads worked in it
  broke runs under node. On the example plate every step gives the same
  tables on four threads as on one (`threads.test.mjs`).
- **Sharing memory needs a page kept apart from other sites**, which a
  server asks for with two headers. GitHub Pages cannot be told to send
  them, so `sw.js`, a service worker for `/app/` only, adds them to every
  file of the page on its way; it stores nothing. It asks for the page
  itself afresh on every load, and a new service worker waits until no
  page of the old one is open, so that a page keeps the worker it was
  loaded with. `isolate.js` registers it
  and loads the page once more on the first visit. Where a browser does
  not go along (private windows of some), or a shared memory of that size
  cannot be had, the page uses the build for one thread and says so in its
  header, with the reason (`Engine.threadState`, `ONE_THREAD` in
  `engine.js`). The program ends every long stretch of work with the
  number of threads it ran on (`logging/progress.rs`), which is how to
  tell from the messages whether the threads were used.
- **The program runs in a worker** (`worker.js`, driven by `engine.js`), so
  the page stays responsive and a run can be stopped. Every run gets all
  files of the page; the log of every run is `immunediscover.log`, as in a
  folder on a computer.
- **The forms come from the program.** `immunediscover describe` (not
  listed in the help) prints every command with its arguments, their help,
  defaults, choices and help headings as JSON; `spec.js` and `forms.js`
  turn that into fields and a filled form into a command line. A new
  option appears on the page without a change to the page. Fields left
  empty are not passed, so the program's defaults and `-g` presets apply;
  the presets shown in empty fields are read from `--show-presets`.
- **`pipeline.js` is the only place that knows the steps**: their order,
  which result feeds which input, and which few options stand before "More
  options". A test checks that every command, argument and option named
  there exists in the program.
- **The plate** (`platemodel.js`, `plateview.js`) gathers per well what the
  result tables say. A well is the row of the index sheet, laid out along
  the rows of the plate (wells 1-12 are A1-A12). Its two indices come
  from the sheet or from the table of wells of `preprocess demultiplex`.
  A measure says which of its ends is the good one (`better` in
  `METRICS`); `scaleOf` then holds every well against the median of the
  plate, and `plateview.js` colours it from red over a neutral grey to
  blue, in steps of equal lightness on both sides and with ramps of
  their own for the light and the dark page. A measure without a good
  end keeps one hue. The reads that may have gone from well to well
  (`countSpill`) are summed from what `search exact` wrote and have a
  view of their own, the only one with rings and arrows.

| In `web/` | Holds |
|---|---|
| `index.html`, `css/app.css` | The page and its looks; light and dark. |
| `js/main.js` | Only the wiring: the page state, the engine, the workflow, the kept analyses and the views, as `window.immunediscover`. |
| `js/state.js` | An analysis (`Analysis`: its files, forms and runs, plate, what is shown of it and how it is kept), a run of the ticked steps in it (`Series`), and the page (`PageState`: what it brings itself, and the analysis on it). Work that takes time is given the analysis when it begins and writes into no other; putting another on the page (`put`) puts another object there. The marks "a step is running", "the ticked steps are running", "it is being kept" and "something is being fetched" are set only by `whileRunning`, `Series.run`, `whileKept` and `whileLoading`, which take them off however the work ends. |
| `js/steps.js` | What follows from an analysis alone: forms, the names of results, which input a step is given (`passedOn`) and why it is given none (`heldBack`), the step the page begins at, and when a step counts as failed (`tooFewOf`). |
| `js/workflow.js` | Running a step and the ticked steps, and sorting rows by what is excluded (`Workflow`). |
| `js/keeping.js` | Keeping, opening and deleting analyses (`Keeping`). It writes the analysis on the page after every change. Another one takes its place through one method (`#replace`), once it is there as a whole and nothing of the one before is lost without asking. |
| `js/view.js`, `js/railview.js`, `js/benchview.js`, `js/resultsview.js`, `js/analysisview.js` | Drawing: `viewOf` gives one object that draws each part of the page; the list of steps with its ticks, the form of a step, the results, and the header of the analysis. The sentences they show come from functions without the page (`stepNote`, `seriesSaid`, `runHint`, `tabsOf`, `analysisStatus`, `threadsNote`). |
| `js/adding.js` | Adding files to the page. |
| `js/current.js` | Whether the server still has the version of the page of this tab: the note of the version in a page, the comparison with the page fetched afresh, and the notice that says to reload. |
| `js/engine.js`, `js/worker.js`, `js/program.js`, `js/wasi.js` | Running the program. |
| `js/threads.js`, `js/isolate.js`, `sw.js` | Threads: the shared memory, waking workers, and getting the browser to allow it. |
| `js/spec.js`, `js/forms.js`, `js/pipeline.js` | Commands, forms, steps. |
| `js/explain.js`, `js/columns.js` | Words that explain themselves in a note (`explained`, `th`), and what the columns of the tables of sequences hold. `columns.js` is written from `docs/columns.md` by `scripts/web-columns.py`, so the page and the documentation say the same; CI checks that it is up to date. |
| `js/database.js` (genomes) | The human genomes the page offers, as the 2bit files UCSC serves. A test in `tests/guide.rs` checks that they are the ones the program knows. |
| `js/database.js`, `db/kiarva/` | The alleles that come with the page (human IGH of KIARVA, under their own licence, CC BY-NC 4.0), and which file is suggested for a step: one of yours first, the page's when you have none. `manifest.json` says which version of KIARVA the files are; [updating them](#the-alleles-of-kiarva) is one command. |
| `js/platemodel.js`, `js/plateview.js`, `js/charts.js`, `js/results.js` | Plate, charts, summaries, table preview. |
| `js/alleletable.js` | The rows of a table of sequences put together for counting: one per sequence of a well, one per sequence of a donor. A table has several rows of one sequence where a donor sits in two wells or `--flank-variants` is above 1; everything on the page that counts sequences or donors goes through here. |
| `js/genomeplaces.js` | Where the sequences lie in the genome, from the columns of `search genome`, and what may be said of a place: whether the genome holds the sequence unchanged, and whether another place is as near. `results.js` draws it. |
| `js/spillview.js` | Possible spill-over on the plate: the ring and the count on a marked well, the arrows from the wells its reads may come from, and what the note of the well says. Which wells are marked is read from the columns of `search exact`, and what a mark rests on from the table of its `--spill-output`: the wells by how likely the reads came from each and how many of its alleles are found (`wellsBehind`), those that are nearly as likely as the first (`nearlyAsLikely`), and the alleles beside one well (`besideWell`). Results of version 0.13 and before, whose wells were marked by another rule, are shown with what they have. |
| `js/excluded.js`, `js/excludedview.js` | Donors and alleles left out of what a step passes on. The page holds the names per step (`state.excluded`); `table exclude` sorts the rows into `<result>.included.tsv.gz`, which the later steps are given (`passedOn` in `steps.js`), and `<result>.excluded.tsv.gz`. `state.sorted` says for which result and names they were sorted (`sortedBy`); while that is not what is excluded now, or when it failed, the step passes nothing on. What a step read when it ran is kept with it (`state.read`), and a step whose input is now another file is out of date (`behind`). |
| `js/kept.js` | The analyses kept between visits: a folder per analysis in the storage of the browser (the origin private file system), with its files and `analysis.json`, what was set and run. A file that is kept is never written over: a save writes new files into `files-<revision>/`, then the description, which names the folder of every file, and then removes what it no longer names. |
| `js/align.js`, `js/regions.js`, `js/differences.js` | Where a new sequence differs from the database: the columns `db_differences` and `named_after_differences` read and the two sequences written one above the other, the regions read from the table of `fasta regions` ([Regions](web-app.md#regions)), and the drawing of both. |
| `js/series.js` | The rules of running the ticked steps one after the other, and of the name of the plate: the order of the ticked steps, which input an earlier ticked step writes and which is still needed, and the name a result gets. `railview.js` draws the ticks and the button under the list of steps, and `workflow.js` runs the steps. |
| `js/merge.js`, `js/mergeview.js` | The step that merges read pairs: the tables it writes beside the merged reads, and the summary drawn from them. What became of the pairs, the pairs by length of the merged read and the qualities base by base give the figures and the curve of the merged reads. The two reads by cycle, the pairs by length of the overlap and the pairs by how much of the overlap agrees give the part on how the two reads agree, which `js/pairsview.js` draws: three figures, one chart of both reads that answers the pointer, and the curve from which the limit is chosen and the step run again. `js/pairexamples.js` draws the pairs the program sampled (`.differences.tsv`, `.sampled-pairs.tsv`): the pairs by number of differing bases, and for the chosen number each pair as R1, R2 and the merged read, base by base; `columnsOf` in `js/merge.js` places the three reads in columns. The page merges nothing itself. `js/mergenotes.js` writes the notes on the reasons for not merging, from the settings the run wrote (`.settings.tsv`) and the tables: the setting that left the pairs out, how the pairs left out and the merged ones are spread over the measure it limits (`quantilesOf`), and a plot of the two with the limit, in which dots stand for equal numbers of pairs (`marksOf`). `shareThrough` counts, for this step and for the one that splits reads into donors, how much of what went in came out: under half, the step shows as failed (`tooFewOf` in `steps.js`). |
| `js/chimera.js`, `js/chimeraview.js` | The step that tells chimeras apart: the answers of `analyze chimera` read once per sequence, a sequence laid between the two it could be joined from, and the summary with one answer per sequence and what it rests on. |
| `js/onplate.js`, `js/onplateview.js` | Where a sequence lies on the plate: its reads in every well and the two indices of the wells. Which wells the reads of a well can have come from is read from the columns `plate_…` that `analyze chimera --indices` writes. |
| `js/absorbedview.js` | For a new sequence found with `--absorb-errors`: where the reads counted with it differ from it. |
| `js/dmodel.js`, `js/dmodelview.js` | The model `discover dgenes` learned, read from the table the command writes beside its result, and its drawing: the chain of parts, a logo per signal, the lengths, and the sequences found against it. |
| `js/haplotypes.js`, `js/haplotypesview.js` | Haplotypes: the tables of `analyze haplotypes` put back together (the haplotypes of every stretch, the blocks, the alleles that sit on one chromosome two at a time, the alleles of one gene in the same donors), and their drawing: the blocks of every stretch with their support, the whole haplotypes behind a fold, and what sits on the chromosomes with an allele that is chosen. Nothing is worked out in the page: which alleles form a block, their support and the order of the genes are the program's. |
| `js/files.js` | The files of the page and their groups. Every file says where it comes from: added by hand, brought by the page, or written by a step, and then in which run. A file that is added never takes the place of one a step wrote (`Files.add`). |
| `js/runs.js` | What a run of a step wrote: its result by the name it was given, and the other files of the same run (`producedBy`). |
| `js/tables.js`, `js/log.js`, `js/zip.js`, `js/dom.js`, `js/paths.js` | Reading tables, the program's messages, several files as one .zip, building elements, names of files in one form (`./a.tsv` is `a.tsv`). |
| `fonts/` | Instrument Sans and IBM Plex Mono (SIL Open Font License), served with the page. |
| `test/app.test.mjs` | The example plate through every step as WebAssembly, forms to command lines, tables to the plate. Run in CI. |
| `test/threads.test.mjs` | The threaded build on four threads against the build for one. Run in CI. |
| `test/page.test.mjs`, `test/node-engine.mjs` | The parts of the page behind what it shows: its state, the steps, running them with the program compiled to WebAssembly (`NodeEngine` answers as the worker does), keeping analyses, and the sentences of the views. The drawing itself needs a browser and is not tested here. |
| `test/analyses.test.mjs` | What becomes of an analysis when another is opened, begun or deleted while a step runs, rows are sorted or a file is written, and when it cannot be kept. Run in CI. |
| `test/kept.test.mjs`, `test/meanwhile.mjs`, `test/folder-server.mjs` | Keeping an analysis when a save breaks off, two browsers keep one analysis at the same time, or a file is not the one that was kept; and what the tests make such things happen with: gates, folders that are slow or full, and a server of analyses in memory. Run in CI. |
| `test/plate.test.mjs` | The plate from the index sheet and the tables, and the numbers of the spill-over rule held against those in `src/columns/spill/`. |
| `test/alleletable.test.mjs` | Sequences and donors are counted once, whatever the number of their rows; the share of heterozygous genes with donors that cannot be told. |
| `test/genomeplaces.test.mjs` | What the page says of a place in the genome, also where bases were not read. |
| `test/current.test.mjs` | The version check of `current.js`: what counts as another version, that a failed check holds up nothing, and that a tab of an earlier version starts no step. |

The page loads nothing from other sites: no fonts, scripts or counters.
It keeps nothing in the browser either; the service worker only passes
files on. Its `Content-Security-Policy` (a `<meta>` in `index.html`)
holds it to that: its own files, the genomes of UCSC, WebAssembly
compiled from its program (`'wasm-unsafe-eval'`), its icon as a `data:`
address, and no script or style written into the page. A style set
from the code goes through `element.style` (`h` in `dom.js` does so for
a `style` attribute), which the policy allows; a `style` attribute in
markup or set with `setAttribute` it refuses.

Limits of the browser, as things stand:

- Threads need a browser that lets the page share memory; elsewhere long
  steps run on one thread. With threads the program holds just under 4 GB
  of address space from the start (untouched memory costs nothing on most
  systems).
- WebAssembly addresses 4 GB of memory, and the program holds the table
  of reads while it works ([Memory](#memory)). Plates with many millions
  of reads will not fit.
- Other programs cannot be started: `--assign-with blast` is not offered,
  and `search genome` cannot fetch with `curl`. The genomes at UCSC are
  instead files of the page that hold only an address (`database.js`);
  the worker opens such a file as a `RemoteFile` (`wasi.js`), which
  answers every read of the program with a request for that range of
  bytes. The program reads it as it reads a 2bit file on a disk.
- Nothing is kept when the tab is closed; results are downloaded.

## KI allele recovery self-check

`ki-check` answers one question: does discovery still find the alleles
that are known to be in the KI donors? It takes the alleles of the cohort
(names with `_S`) out of the database, runs `discover alleles` on the KI
plates for V, D and J with what is left, and reports for each gene segment
how many of the held-out alleles came back. Sequences it reports beyond
those are counted as well; some of them may be real.

A held-out allele is found when a row of the table shows its sequence
(column `sequence`), whatever the row is called: a name is given by the
program that is being checked and proves nothing. A row counts as a new
sequence when its `db_distance` is not 0. The table therefore needs the
columns `allele_name`, `sequence` and `db_distance`, which `discover
alleles` and `discover dgenes` write. An allele of the cohort whose
sequence is also in the database under a name without `_S` is not held
out by taking its name out: it is no target, and the report names it.

It needs the folder `ImmuneDiscover-IGH-2026-Check` with the human data,
so it runs where that folder is, not in CI. From anywhere in a clone of
this repository:

```
cargo ki-check /path/to/ImmuneDiscover-IGH-2026-Check
```

builds the program as it is in the clone and runs the check. The folder
can be named once instead, for example in `~/.bashrc`:

```
export KI_CHECK_ROOT=/path/to/ImmuneDiscover-IGH-2026-Check
cargo ki-check
```

The run ends with a table and a verdict:

```
==============================================================================
KI check of immunediscover 0.7.0, reads assigned by the built-in aligner
==============================================================================
Segment   Targets  Recovered  Missed  Other new sequences         Time
V              41         40       1                   12   3 min 12 s
D               3          3       0                    1         40 s
J               2          2       0                    0         38 s
------------------------------------------------------------------------------
Targets: alleles of the cohort held out of the database. Other new sequences:
reported sequences outside the database that are not targets.

1 of 46 target alleles was not recovered:
  V  IGHV1-46*01_S9407

FAIL: 1 of 46 target alleles was not recovered.
```

(The numbers above are made up.) With every target recovered the last
line is `PASS` and the exit status 0; otherwise the status is 1 and the
missing alleles are named.

| File in `analysis_results_rs/` of the check folder | Holds |
|---|---|
| `final_report.txt` | The table and the verdict. |
| `analysis-{V,D,J}.txt` | Per gene: targets and how many were found, the missing ones, and the names of the other new sequences. |
| `KI-alleles-{V,D,J}.tsv.gz` | The tables `discover alleles` wrote. |
| `work/` | Intermediate files of discovery. |

The reports hold allele names and counts, no donor identifiers and no
sequences.

Before anything runs, the check names every input file it does not find:

| File in the check folder | Holds |
|---|---|
| `data/KI/KI_IMD_IGHV_old38-42.demultiplexed.combined.tsv.gz` | Reads of the V plates. |
| `data/KI/KI_IMD_IGHDJ_old38-42.demultiplexed.combined.tsv.gz` | Reads of the D and J plates. |
| `data/db/KI+1KGP-IGH{V,D,J}-SHORT.fasta` | Database alleles and `_S` alleles together. The check splits them into `data/db/origin/` (given to discovery) and `data/db/target/` (to be found). |
| `data/db/alleles.tsv` | Columns `db_name` and `cohort`; the targets are the `_S` alleles whose cohort contains `KI`. |

| Option | Default | Meaning |
|---|---|---|
| `--genes LIST` | `V,D,J` | Gene segments to check. |
| `--out-dir DIR` | `analysis_results_rs` in the check folder | Where tables and reports go. |
| `--skip-discover` | off | Score the tables of an earlier run again without running discovery. |
| `--reuse` | off | Reuse intermediate files of an earlier run. By default everything is worked out again, so that the result is that of the version being checked. |
| `--assign-with builtin\|blast` | `builtin` | The aligner, as in `discover alleles`. `blast` checks the legacy assignment; give that run its own `--out-dir`, so that the two sets of reports can be compared. |
| `--min-identity SHARE` | 0.7 | As in `discover alleles`, for the built-in aligner. |
| `--work-dir DIR` | `work` in the output folder | Intermediate files of discovery. |
| `--allow-misses` | off | Exit with status 0 even when targets are missing; they are still named. |
| `--absorb-errors` | off | Run `discover alleles` with `--absorb-errors`. The verdict then says whether an expected allele is lost, and how many more unexpected sequences are reported, with reads one difference away counted with their sequence. |
| `--d-by-signals` | off | For the D genes, run `discover dgenes` (the model of D genes with their signals) in place of `discover alleles`, and score its table in the same way. |
| `--min-signal-log-odds` | 1 | With `--d-by-signals`: `discover dgenes --min-signal-log-odds`. -1000 keeps every read. |
| `--min-heptamer-prob` | none | With `--d-by-signals`: hold both heptamers to this probability (`discover dgenes --min-heptamer-prob-pre` and `-post`). With 0.05 and `--min-signal-log-odds -1000` the D genes are found as they were before the signals were weighed together, to compare. |
| `--max-fp-rate PERCENT` | none | Also fail when more than this share of the new sequences of a segment are not targets. |
| `--evidence` | off | Also write the evidence statistics described below. |

A segment for which the check folder names no target is pointed out, and a
run without any target fails: it would have checked nothing.

The thresholds of discovery are fixed in `ki_resolved` (`src/bin/ki_check.rs`)
and printed at the start of each segment. For V they are stricter than the
`-g V` preset (`--min-count 15`, `--min-ratio 0.083`, `--min-length 299`,
`--max-distance 10`, `--min-relative-length 0.98`); D and J use their
presets with flanks of 20 bases, `--min-count 10` and `--min-ratio 0.01`.

A made-up check folder with the same layout is run in CI
(`tests/ki_check.rs`): it holds one held-out allele each for V, D and J,
and checks that a found allele passes, a missing one fails and is named,
and that missing files are reported.

### Evidence statistics (`--evidence`)

`discover alleles` writes the evidence columns for every call. This option
checks them against alleles held out of the database.

```
cargo ki-check /path/to/ImmuneDiscover-IGH-2026-Check --evidence
```

runs discovery with `-v`, so that the unfiltered clusters are kept, and then
reports how well the evidence separates the KI targets from everything else
(`evidence-{V,D,J}.txt` in the output directory). With `--skip-discover` the
`KI-alleles-*.unfiltered.tsv.gz` tables must already exist. The report is
aggregate only: no donor identifiers and no sequences. `--evidence-list 0`
also drops the lists of gene and allele names.

How the evidence is computed is described in [Evidence columns](evidence.md).

Results stay per donor. The truth, however, is known per sequence, so the
report judges every sequence on the donor where its evidence is strongest
and compares the KI-cohort targets with the other non-database sequences.

What to read in the report: the amplification section says whether the
"equal copies" premise holds; the unit section names the genes with more
than two copies; the evidence section shows, per kind, the artifacts
counted, the numbers expected higher up and the candidates found; the cost
table says how many other sequences a cut on the evidence removes from
the calls of the count thresholds for every target it would cost, starting
with none; the distance table and the two lists show what remains.
`discover alleles` writes the evidence as columns and does not filter by
it.

## Layout

The crate is a library plus a thin binary. Dependencies point downwards
only: `cli → commands → columns → evidence → {frame, io, seq, align,
pairs, stats, filters} → error → distance`. No module uses a module that
uses it, directly or through others; `tests/layers.rs` reads the uses
from the sources and fails when a circle appears.

```
src/
  main.rs, lib.rs, error.rs
  logging/    what the program tells the person running it: the `info!`
              and `warn!` messages (mod.rs), the progress bar (progress),
              colour on a terminal (style), the log of the run (run_log),
              bar charts (chart)
  cli/        clap definitions only: one file per command group, BLAST
              presets, validators, the options of every command
              (log, colour, charts) and the completion script for the
              shell, written from the command tree (completions.rs).
              Converts arguments into
              the commands' *Params structs; contains no analysis code.
  commands/   one module per sub-command, each exposing `Params` + `run`
    preprocess/  merge_pairs/{layout (FASTQ or FASTA, as the name of
                 the output asks), reader (the two files side by side),
                 merge, summary (what became of the pairs, counted),
                 tables (the tables beside the merged reads), charts,
                 advice (the report)},
                 demultiplex/{written (the names of the files of a run),
                 checks (inputs refused before a read is read), fate
                 (what becomes of a read), assign (the reads of a file
                 given to their donors), given (the table of the reads),
                 of_wells (the table of the wells), counts, read_files
                 (the reads written beside the table), report},
                 pattern (where the indices of a well lie in a read,
                 compared base by base), array_index
    search/      exact/{command (the steps of the command), searched
                 (which alleles are looked for), genes (what is known of
                 the genes before the reads are counted), scan (the
                 reads: one version per well, allele and neighbouring
                 bases), rows (the typed rows the steps hand on),
                 summarize (counts, ratios and thresholds), plate (the
                 plate columns the filters, the chart and the references
                 go by), frequencies, refgene, chart, tables (the tables,
                 made of the rows at the end), messages, files, flanks,
                 border, signal, thresholds}
                 heptamer/{ends, identity, summary} (where an allele
                 ends in a read, what the sequence is, the table),
                 genome/{source, chromosome, classes (in which class a
                 record is searched, and which are left out), locate (the
                 genomes one after the other), places, columns},
                 nearest (reads against a database with the built-in
                 aligner, table or BLAST-style output)
    discover/    alleles/{params, plate (the reads, every read once),
                 flanks/{mod, learn, seen, contexts, versions, locate,
                 table} (the flanks of every allele), junction/{mod,
                 pieces, reads} (where a gene ends, by the database and
                 by the reads), searched (the search database
                 of a run), said (what a stored step had to say),
                 assign/{mod, matches, places, groups, blast} (reads to
                 alleles), trim and cut (flanks cut off), identity (what
                 a sequence is), place (which gene it lies in),
                 candidates, count, absorb, thresholds
                 (which rows are reported), flank_split,
                 report (the rows as they are named and written),
                 messages/{mod, flanks, untrimmed}, workdir}
                 (`discover alleles`),
                 hsmm/{signals (the spacers on the two sides), training
                 (what is learned from), model, scan, gather, report}
                 (`discover dgenes`)
  columns/    the columns shared by the tables of sequences, each computed
              in one place: mod (the names of the identity columns, the
              order of every table, working names to written ones),
              counts (count, ratio, full_count, full_ratio, flank_index
              and their thresholds, on a table or on typed rows),
              flank_versions (which reads are one version of the bases
              beside a sequence), plate (totals and
              medians across donors), evidence (the evidence columns for
              any table of counted sequences), read_quality (expected
              errors of the reads behind a row), spill/{plate,
              background, likelihood, naming, tables} (whether a donor
              may hold reads of another well)
    analyze/     genotype/{alleles, call},
                 chimera/{plate (every sequence of a well once), join
                 (a sequence as two others joined), hmm (the model of
                 CHMMera), errors (the error rate of a plate), verdict
                 (the answer and its reason), table, words},
                 wells (reads that came from another well),
                 joined (donors who lack genes the way cells do that
                 joined their gene segments),
                 haplotypes/{cohort (what was seen), site (one gene),
                 pool (the model: how probable a cohort is), sample
                 (what the donors carry, by sampling), run (a run of
                 genes, built gene by gene), stretches (where a locus
                 is cut), pairs (what the haplotypes say of two alleles
                 at a time), same_gene (the alleles of one gene in the
                 same donors), blocks (alleles that are inherited
                 together), limits, tables, report}
    table/       join, filter, transform, simple, to_fasta, collect, exclude
    fasta/       keyed_set, merge, diff, regions
  serve/      `immunediscover serve`: the files of the web app that
              build.rs put into the program (page), just enough of HTTP
              to hand them to a browser (http), the folder of the
              serving computer that the page keeps analyses in (folder),
              and the address that is printed (mod.rs)
  frame/      small typed data frame: the type of a column found from
              its cells, groups in the order of their first row, stable
              sorts with missing values, join row order, float printing
  io/         TSV/CSV, read in blocks and written in pieces, cells
              passed on as text where a command only moves them; every
              result written under `<name>.part` and renamed when it is
              complete, and locked for its run (`<name>.lock`, lock.rs,
              which the work folder of `discover alleles` uses as well);
              record/{names, noting, placing, table} (the record of a
              run beside its results: which files are of one run, what
              was read and written, and how they are put in place
              together);
              FASTA, FASTQ, reads in either layout,
              gzip sniffing; bgzf (blocked gzip and its index);
              inputs: the check of the files of the command line;
              index_sheet: the index sheet of a plate
  distance.rs edit and Hamming distance; uses no other module, so that
              every module, the errors included, may use it
  seq/        gene types, allele naming (`_S####` hashes), the order of
              gene and allele names as a person reads them (gene:
              `name_order`), DNA helpers, multi-pattern search, database
              loading, the reads of a plate gone through in portions
              (demux), the order of genes along a locus (locus)
  align/      the built-in aligner: search (nearest subject per read,
              both strands, all cores), seeds (word index and diagonal
              votes), edits (the fewest differences, without an
              alignment), gotoh/{scoring, band, weights, path} (the
              banded alignment that has them);
              genome with genome/{aligned, nearness} (sequences in a
              genome, and which place counts and is nearer); banded
              (a sequence placed near a diagonal of a text); chance
              (how many differences a match may have before chance
              explains it)
  pairs/      merging the two reads of a pair: settings (what decides
              whether a pair is merged) and limits (which limits say
              more than chance does), quality (the quality of a base
              seen twice), overlap (every way the reads can lie on each
              other, and the one that keeps the limits), laid (the two
              reads laid on each other, and the merged read they give),
              merge (one pair to one read, step by step), outcome (what
              became of a pair, or the reason it is left out), expected
              (the expected number of errors of a read, and its place in
              a read name)
  stats/      hypergeometric tail, tails of the normal, binomial and
              beta-binomial distribution (tails), who has a thing and who
              shows only strays of it (held), how donors pair two alleles
              (pairing), Benjamini-Hochberg, descriptive statistics,
              random numbers from a seed (random)
  filters/    `RowFilter` trait and the threshold filters combined by
              `GermlineFilter` (reports rows removed per criterion)
  evidence/   copies, relation to other sequences, plate context, the
              artifact rate and recurrent artifacts behind the evidence
              columns of `discover alleles`; wells (which donor a well
              holds), chromosomes (how many chromosomes carry a gene, by
              how many donors hold none, one and two), complement
              (sequences outside the database that take the place of the
              alleles of a gene)
  platform.rs what differs when the program runs in a browser tab
  renamed.rs  the columns and options that 0.18.0 renamed, and what is
              said where an old name is met; uses no other module
  check/      the KI check: layout (the files of the check folder),
              allele_recovery (which held-out alleles were found),
              verdict (the table and PASS or FAIL), and the evidence
              report
  bin/        ki_check.rs, the program of the KI check;
              genome_regions.rs, which works out once per assembly the
              stretches of a genome that `search genome` fetches
              (`cargo genome-regions`)
web/          the web app (see "The web app" above)
tests/
  common/     what the files below share: the synthetic plate, running
              the program, the files of a folder, tables as rows,
              made-up genes, reads and databases
  ki_check.rs the KI check on a made-up check folder: held-out alleles
              found for V, D and J, a missing one named, missing files
  pipeline.rs end-to-end runs of the program on a small synthetic plate:
              demultiplex, search exact, analyze genotype, align, and
              discover alleles with both aligners (the BLAST runs need
              BLAST+ and are skipped without it)
  merge_pairs.rs
              merging read pairs from the command line: the result
              against a second implementation of the guide's rule that
              lays the reads on each other base by base (`rule`), the
              settings, merged reads on to demultiplexing, and files that
              do not belong together
  data/pairs/ 150 synthetic read pairs (random fragments from a fixed
              seed)
  dgenes_genome.rs
              `discover dgenes` on real D genes with the bases that
              surround them in the genome: every gene is left out of the
              database once, and must be found; also with its family, and
              with few known genes
  data/dgenes/
              those genes: human (GRCh38) and mouse (mm10), heavy chain
              and T cell receptor beta and delta
  demultiplex.rs, search_exact.rs, heptamer.rs, nearest.rs,
  genome.rs, discover_alleles.rs, dgenes.rs, genotype.rs,
  haplotypes.rs, chimera.rs, tables.rs, fasta.rs
              one command each (`table` and `fasta` a file for their
              commands), from the command line, on made-up data whose
              right result follows from how it was made
  reads_table.rs, evidence.rs, spill.rs, options.rs, records.rs
              what several commands share: the reads table, the
              evidence columns, the mark of spill-over, options that
              several commands take, the record of a run
  layers.rs   no module uses a module that uses it
  guide.rs    the guide and the program name the same commands and
              options: every option is in the guide, and the guide names
              no option or command that does not exist
  completions.rs
              completion with the Tab key, tried in a real bash
  serve.rs    `immunediscover serve`: what a program without the page
              says, and, with the feature `serve`, that every file of
              the page is served as it is in web/ and that analyses are
              kept in the folder of `--work-dir` (run where the page is
              tested, after the program for the browser was built)
  run_log.rs  the log of a run and the colours, end to end
  wrong_input.rs
              what the program says when it is used wrongly: every
              command with missing, empty, damaged and misplaced files,
              tables without the needed columns, and option values that
              are not allowed
scripts/      web-app.sh (build the program for the browser, serve or
              copy the page), web-columns.py (web/js/columns.js from
              docs/columns.md), make-example-plate.py (the example plate
              of the page), update-kiarva.py (the alleles that come with
              the page), region-anchors.mjs (where the regions of a V
              allele are counted from);
              check-haplotypes.py and check-spillover.py (made-up cohorts
              and plates whose truth is known, against which `analyze
              haplotypes` and the spill-over mark are measured);
              check-genomic.py with genomic_plate.py (plates made
              molecule by molecule from the genes of seven loci as they
              stand in the genome, data/genes-GRCh38.tsv.gz, run through
              the whole program);
              compare-merging-with-usearch.sh, compare-merging-with-pear.jl
              and compare-chimera-with-chmmera.jl (the same inputs through
              another program, side by side; a difference is looked into,
              not copied)
docs/         the user guide (this site); mkdocs.yml at the top level
```

Design rules followed throughout:

- **Commands are plain functions of a parameter struct.** Nothing below
  `cli/` knows about clap, so every command can be called from tests or from
  other code.
- **One responsibility per file.** Most source files hold under 200
  lines of code (189 of 283, not counting tests, blank lines and
  comments; the median is 139). Two hold more than 500:
  `align/search/nearest.rs` and `cli/table.rs`, which only says the
  options of the commands of `table`.
- **No fault is kept.** A behaviour is right or wrong by what the
  result means to the person who reads it. That immunediscover.jl,
  usearch, BLAST, BioAlignments.jl, CSV.jl or CHMMera does the same is
  no reason to keep it, and that they do otherwise is no fault. Where a
  method of another program is used, this guide says which part and why
  it is right here; where the program departs from it, the guide says
  that too ([Where the program came from](#where-the-program-came-from)).
  Writing a fault into the guide does not make it a feature: a result
  that misleads is mended, not described.
- **Tests state what is right.** What a test expects is worked out by
  hand or by a second, plain implementation written for the test (the
  plain programmes in the tests of `align/gotoh/`, `align/edits.rs`
  and `align/search.rs`, `tests/data/pairs/reference.py`), not taken
  from the output of another program or of an earlier version.
- **A result does not depend on what should not decide it**: not on the
  order of the reads or of the rows of a table, not on the number of
  threads, not on the flanks a sequence happened to be matched with,
  and not on the name a sequence was given. Sequences are compared by
  their bases; a name says nothing about a sequence being new.
- **Traits for open-ended variation** (`RowFilter`); enums for closed sets
  (gene type, linkage, join kind); plain structs elsewhere.
- **Names say what a thing is, and the same thing has one name.**
  Commands are named after what they find or do, not after the method
  (`discover alleles`, `discover dgenes`); the method is in the first
  line of the help. Options are lower case with hyphens; thresholds
  start with `--min-` or `--max-`; `--min-count`, `--min-ratio`,
  `--name-column`, `<READS>` and `<ALLELES>` mean the same in every
  command. Each command has a one-line summary, option groups under
  headings where there are many, and an example. Names from before 0.6.0
  (those of immunediscover.jl) are not accepted and not translated: the
  help is where the names are. The columns and options that 0.18.0
  renamed are refused with their new name (`renamed.rs`), and none is
  read under the other. Tests in `cli/mod.rs` hold the rules.
- **Charts show what a person should notice, and only that.** A chart
  (`logging::chart::Bars`) is drawn on a terminal, written as plain
  lines elsewhere, and always written to the log. There are five: what
  became of the read pairs and the lengths of the merged reads
  (`preprocess merge-pairs`), reads per donor (`preprocess demultiplex`),
  reads per gene (`search exact`) and what every threshold leaves
  (`discover alleles`). The chart of `search exact` shows the reads of a
  gene and the number of donors with it, which is what tells how well a
  gene amplified.
- **Merging read pairs.** `pairs/` takes from
  `usearch -fastq_mergepairs` (usearch 12) what is right for these
  reads: the cut of the tail, the join, the choice of the base, the
  qualities of Edgar and Flyvbjerg (2015) and the defaults. The search
  for the overlap is its own (`pairs/overlap.rs`). Every way of laying
  the two reads on each other in which they agree on a stretch is
  looked at (words of five bases give the places, on every way a word
  lies on; a stretch is grown until its score has dropped by more than
  8 and counts from 16 bases with a score of 12; a way without such a
  stretch is looked at once as a whole and counts when its overlap has
  16 bases and that score, so that every way that keeps the limits as
  they are without options is found), the limits are tested
  on the whole overlap of each way, and a pair is merged when exactly
  one way keeps them (`overlap::choose`). A pair that fits in more than
  one way is left out and counted ("more than one overlap"): its reads
  do not say how long the fragment is. usearch lays the reads where one
  stretch agrees best and tests the limits there alone, which gives up
  pairs whose fragment repeats a stretch and merges others at a length
  that their reads do not decide. The code is written for this program
  from the published description; nothing is taken over from the source
  of usearch, which has another licence (GPL-3).
  `tests/data/pairs/reference.py` is a second implementation, in
  Python, made to compute what the tests expect; the two agree base by
  base and quality by quality. A change in `pairs/` that changes a
  merged read is a change of behaviour, not a refactoring.
  `scripts/compare-merging-with-usearch.sh` counts how the merged reads
  of this program and of a usearch installation agree: it shows where
  the two differ, it is not there to make them agree. It gives
  `--max-differences 5`, the one limit that usearch has and this
  command does not have unless it is asked for (`Settings::default`).
  What the report says about the two reads (`.two-reads.tsv`,
  `.overlaps.tsv`, `.identities.tsv`, `.differences.tsv`,
  `.lowest-qualities.tsv`) is counted
  beside the merging and changes no merged read. The sampled pairs
  (`.sampled-pairs.tsv`) are laid out and joined by the function that
  merges (`pairs::laid::joined`); they are the pairs with the lowest
  hash of their name, so the sample does not depend on the order of the
  reads or on the number of processors.
  `scripts/compare-merging-with-pear.jl` holds the merged pairs of a
  run against those of PEAR, which merges by another rule and usually
  more: it says how many more, and under which settings the two come
  close. It prints counts only.
- **The probability of a chimera is that of the model of CHMMera.**
  `commands/analyze/chimera/hmm.rs` is a port of the default model of
  [CHMMera.jl](https://github.com/MurrellGroup/CHMMera.jl) (Chernyshev
  and colleagues, Bioinformatics 2025): the same states, transitions,
  emissions, the one round of estimating the mutation rates with the
  same counts added, and the same forward pass that keeps apart the
  copies that changed reference. CHMMera.jl is under the MIT licence;
  its notice stands at the top of the file and stays there. What is
  added is said there too: a reference of another length than the
  sequence is laid at its start and at its end. With references of the
  length of the sequence the model is the published one. The tests of
  the file hold the program to an enumeration of every path of the
  model's states on short sequences (`enumerated`), written apart from
  the forward and backward passes; the numbers of longer sequences there
  are the program's own, recorded.
  The model is used because it is the published model for this
  question. A fault found in it would be mended here and said in this
  paragraph; none is known.
  `scripts/compare-chimera-with-chmmera.jl` runs CHMMera.jl itself on
  the same made-up sequences and compares; run it with Julia after a
  change of the model. A change that moves these numbers is a change of
  the method.
  `Mutation::Given`, and `chimera/errors.rs`, which measures the error
  rate of a plate for it, are not part of CHMMera.
- **The haplotypes are held against chromosomes that are known.**
  `commands/analyze/haplotypes/` estimates how common every haplotype
  is; what it writes cannot be read off a table by eye, so
  `scripts/check-haplotypes.py` makes up cohorts whose chromosomes are
  known (mosaics of a few ancestral chromosomes that break more often at
  some places, with genes that are absent, new alleles and missed
  alleles), runs the command on them and counts how many of its
  haplotypes are real, how many of the true ones it finds, how many
  donors get both haplotypes right, whether as many of those said to be
  right with a probability are right as it says, whether the stretches
  end where the chromosomes break, and how many of the blocks and
  haplotypes with each support are real. It then runs the command once
  more with the genes listed from the other end of the locus and counts
  the cohorts that give the same: all of them have to (none did while a
  run of genes was built from the first gene of the list only). Run it
  before and after a change of `pool.rs`, `site.rs`, `sample.rs`,
  `run.rs`, `stretches.rs`, `pairs.rs` or `blocks.rs`, with several
  seeds that the change was not made with; a change that moves these
  counts is a change of the method. Everything the command decides goes
  by one measure, the probability of the cohort (`pool.rs`): a rule
  beside it, for a haplotype of a single donor say, is how donors were
  once called sure of what was wrong. The numbers in the user guide
  under "Blocks" and "How far to trust it" come from it, and so do the
  limits of `Support` and the sentences the page shows beside a support.
- **The whole program is held against plates of genomic DNA of which every
  read is known.** The plate of the tests (`tests/common/plate.rs`) and the
  example plate of the page give every read the one allele of the one
  chromosome it is made from, as genomic DNA has it, and nothing else is
  true of real plates: they are far too even. Their genes are copied
  equally well, no molecule is joined from two, no error is shared by
  several reads, nothing is read from another well. That is right for a
  test that compares a table cell by cell and wrong for judging a method.
  `scripts/genomic_plate.py` makes a plate in the order of the laboratory
  (chromosomes, molecules, copies with their errors and chimeras, indices,
  the sequencer), from blood or from cell lines, with the genes of all
  seven human loci between the bases that stand beside them in GRCh38.
  `scripts/check-genomic.py` runs the steps a user takes and counts the
  alleles found, missed and made up, and the genotypes that are right. It
  checks as it goes that no read that was not joined holds two alleles.
  Its figures for the laboratory are chosen to look like a usual run and
  are not measured on one. Run it before and after a change of a threshold,
  a preset or a rule of counting, on several loci and seeds: a number that
  helps one kind of gene and harms another is fitted to a data set. CI runs
  four small plates of it, two of them of cell lines.
- **The mark of possible spill-over is held against plates whose
  spill-over is known.** `columns/spill/` holds every well against every
  other by a likelihood ratio: `plate.rs` says what every allele is in
  every well, `background.rs` how often it has few reads for reasons of
  its own, `likelihood.rs` how much better the reads of one other well
  explain what a well shows, and `naming.rs` which wells are named for
  it. The well is explained without the other in two ways at once, by the
  background and by reads of the whole plate (`HOPPED`). The second is
  needed: the wells of a plate differ in their number of reads, so with
  the background alone, which is the same for all, a well with many reads
  is marked as soon as indices hop. On plates with half a percent of
  hopped reads and wells of uneven depth 27 of 1,128 wells that had
  received nothing from any one well were marked without it, and none
  with it.
  `scripts/check-spillover.py` makes up plates over the V alleles of
  KIARVA (genes read unevenly, alleles that are read poorly, wells with
  different numbers of reads), adds a share of the reads of some wells to
  others or lets reads hop over the whole plate, runs `search exact`, and
  counts the wells that are marked, those of them for which the right
  well is named first, and the wells that are marked without having
  received anything. Run it before and after a change of
  `columns/spill/`, with several seeds. Wells marked wrongly come first:
  there should be none. The numbers in the user guide under "How far to
  trust a mark" come from it (`--seeds 101` to `130`).
  The page says the rule in words in the note of a well and has the
  numbers for that (`RULE` in `web/js/spill.js`, beside their names in
  the program); `plate.test.mjs` holds them against the program.
  Three rules that read well and fail:
  a limit taken from the numbers of alleles with few reads on the plate
  (the rule up to 0.13.0) marks hardly any well once 30 of 94 wells have
  received reads, because such wells are then what is usual;
  counting only the alleles that are reported finds almost nothing,
  because the thresholds of the command have removed the traces already;
  comparing numbers of reads between wells instead of shares names the
  well with the most reads for everything.
- **A shared column is computed in one place.** `search exact`, `search
  heptamer`, `discover alleles` and `discover dgenes` report sequences
  per donor. What they have in common lives in `columns/`: the identity
  names (`allele_name`, `nearest_allele`, `sequence`, `db_distance`), the
  counts, the plate columns, the evidence and the read quality. A command
  computes its table under whatever working names suit it (the names of
  BLAST in `discover alleles`, `db_name` in `search exact`) and hands it
  to `columns::published`, which renames and orders the columns; only the
  columns one method alone can give stay in the command. A new statistic
  that makes sense for more than one command goes into `columns/` and is
  switched on in each command that can compute it; a test
  (`commands_agree_on_the_columns_they_share`) holds two commands to the
  same numbers for the same allele in the same donor.
- **The quality of the reads travels with them.** `preprocess
  demultiplex` writes the expected errors of every read; `search exact`
  and `discover alleles` gather them where reads are sorted into rows
  (`columns::read_quality::ReadErrors`) and write mean and median per row
  (`READ_ERROR_COLUMNS`), as the last columns. A reads table
  without the column gives empty columns. Nothing is filtered or ranked
  by them.
- **Errors are values**: failures on user input are reported through
  `error::Error` and printed by `cli::failure_report` in the layout of
  clap's own messages.
- **Inputs are checked before work starts.** A command lists its files as
  `io::inputs::Input`s (kind, what the file is for, needed columns) and
  calls `inputs::check` and `inputs::check_output` first. Only the first
  lines of each file are read. All problems are reported together; when
  two files look like each other's kind, the order of the arguments is
  shown. A new command with a file argument gets a line in the grid of
  `tests/wrong_input.rs`. A file that is named and missing stops a
  command: `fasta merge` does not pass over it, and `table collect`
  does not end quietly when its pattern matches no file.
- **Messages name the file, the fault and the remedy.** A table remembers
  the file it was read from (`Frame::origin`), so a missing column is
  reported with it. Option values are checked by `cli/validators.rs`.

## Flanks in `discover alleles`

Reads are matched to the alleles of the database together with the
bases the reads show around them (`--flank-before`, `--flank-after`),
which are cut off again afterwards. No allele is searched by itself
unless both options are 0: a short allele lies in most reads by chance,
and a flank says where an allele starts and ends.
[How the flanks are found](discover-alleles.md#how-the-flanks-are-found)
is the description for users; this is where the code is.

- **`flanks/learn.rs`** gives every allele its flanks (`flanks/mod.rs`
  holds what they are, `flanks/seen.rs` the passes over the reads), in
  the first of four
  ways that gives any: its own reads (the reads that hold it
  unchanged), its gene (the reads that hold any allele of the gene
  unchanged), the reads nearest to it and then to the alleles of its
  gene (only for genes that no read holds unchanged), and the flanks of
  its nearest relative among the alleles that have some. The second and
  the fourth lend an allele flanks that no read was seen to give it;
  `--no-borrowed-flanks` switches them off. The table of flanks
  (`<alleles>.flanks.tsv`) says for every searched sequence which way
  it was (`Source`, column `source`). An allele that reads hold
  unchanged, but with no version of its flanks that `MIN_READS` reads
  share, is left with the flanks of a relative or with none; these
  alleles are kept in `Flanks::no_agreement` and every message about
  them says what the reads lack and names the run without flanks
  (`no_agreement_message` in `messages/flanks.rs`, and `failure_report`
  in `messages/untrimmed.rs` for the reads whose flanks then cannot be
  cut off).
- **`junction`** is the one place that decides where a gene ends: a gene
  goes on for as long as something shows that it does. `pieces.rs` asks
  the database (an entry that lies in a longer entry of its gene).
  `reads.rs` asks the reads: the flanks that all alleles of a gene show
  on one side (`flanks/contexts.rs` holds them by donor) are sorted into
  readings that begin in the same place, and where one flank is seen in
  two places (`shift_between`) one of them is taken for the end: a
  reading that a donor shows in its own right before one that none does,
  then the one that begins like the flanks of more other genes
  (`Starts`), then the one with more reads. Before any version is made,
  the contexts are put right (`Contexts::adjust`): reads that go on
  beyond the end are of a longer sequence and are taken out; where the
  flank begins inside the entry (at most `MOST_BASES_OFF` bases from its
  end) it is taken from there. Every gene with two ends is said with
  what decided it (`TwoEnds`, `two_ends_note`). `trim.rs` follows the
  same rule when a read is cut.
- **`flanks/versions.rs`** sorts the reads of an allele into versions of its
  flanks. Per side, flanks within `--max-flank-variation` of each other
  (a share of the bases they have in common, counted outwards from the
  allele, a missing or added base being one difference) are one
  version, led by the flank most reads show. A version of the allele is
  a pair of sides as the reads show them together; the one with most
  reads is used from `MIN_READS` (3) reads on, a further one from
  `--min-flank-share` of the reads of the allele, at most
  `MOST_VERSIONS` (4). The sequence of a version is the majority base
  by base, as far as half of its reads reach.
- **`flanks/locate.rs`** finds alleles in reads: unchanged (Aho-Corasick over
  the alleles and their reverse complements, the longest allele at a
  place), one difference beside a watched allele, and nearest within a
  tolerance (an allele cut into tolerance + 1 pieces shares one piece
  with any read within the tolerance; the place is then counted near
  that diagonal, `align/banded.rs`). At one place of a read one allele
  counts.
- **`align/chance.rs`** is what guards the flanks. `chance_limit(length)`
  is the largest number of differences at which one place of a random
  sequence lies within reach of a given sequence of that length with a
  probability of at most `CHANCE` (1e-9), from an upper bound that
  counts every placement of the differences. Under 15 bases even the
  unchanged sequence fails; 15 to 18 bases allow no difference, 19 to
  21 one, 22 to 25 two, 40 bases 7, 100 bases 28, 300 bases 97. Three
  things follow from it:
    - A read that holds no allele unchanged counts for the allele
      nearest to it with at most `min(--flank-max-distance, limit - 1)`
      differences (without the option: one per `BASES_PER_DIFFERENCE`,
      20 bases), so that one error in a read of another sequence does
      not bring it within reach. An allele under 22 bases learns from
      unchanged reads only. Whatever is asked for, a read is looked for
      with at most one difference in `FEWEST_BASES_PER_DIFFERENCE` (10)
      bases: the search cuts an allele into one piece more than the
      differences allowed, and shorter pieces lie in every read by
      chance (on the example plate 1.2 s with 29 differences in 296
      bases, 5 s with 33, 238 s with 40). The run warns when that holds
      the number given to less.
    - An allele whose limit is 0 or none (under 19 bases) is *watched*:
      its own reads count only if the reads that show, in the same
      flanks, a sequence one difference away are at most `ERROR_RATIO`
      (50) times as many, in the plate as a whole or in one donor that
      shows the allele with `MIN_READS` reads (`stands` in
      `flanks/learn.rs`). Otherwise its reads are those reads with an
      error.
    - A match of a read is kept only if its differences are within the
      limit at the length of what was matched (`assign/matches.rs`). That is
      also what keeps a run without flanks from reporting chance, and
      why an allele under 15 bases is then not searched at all.
- **Two passes.** Which alleles need the reads near them is known only
  when every read was seen once, so the reads are gone through a second
  time for those alleles alone (`see_near` in `flanks/seen.rs`); a bit per read
  remembers which reads hold an allele unchanged and are settled. The
  result does not depend on the order of the reads or on the number of
  threads.
- **A read counts once.** `plate.rs` hands out the reads; a row that
  repeats an earlier row in name, well, donor and bases is the same
  read and is left out, in both passes and in the assignment; a row
  that shares only the name with an earlier row is a second read under
  that name and is refused (`seq::demux::MetReads`, the one place where
  this is decided for every command that reads the table); a row
  without a name or without bases is refused.
- **What is stored.** The search database (`<alleles>-with-flanks.fasta`)
  and the table of flanks are written together under one key
  (`workdir::Fingerprint`): the reads (the checksum and the size of
  what the file holds, `workdir::content_of`: neither its name nor the
  time it was written says what is in it), every sequence of the library with its name and
  whether it is a pseudogene, and every setting of the flanks. The
  build of the program is part of every key, so a change of the code
  that learns never meets what older code stored. Beside the key stands
  the checksum of the stored file (`workdir::all_current`): a file that
  was cut short or changed is named and made anew. Files without their
  key are not taken for valid.
- **After the match** the flanks are cut off (`trim.rs`: the matched
  part is aligned once more to the allele with its flanks, and the
  sequence is what stands opposite the allele; of all layouts with the
  fewest differences the one with the fewest in the flanks counts, then
  the one that leaves the fewest bases of the read to them, which is the
  same rule at both ends), and the sequence is
  looked up by itself (`identity.rs`: the allele it is, or the one with
  the fewest differences, as far as `--max-distance`; pseudogenes are
  asked first, and of equally near entries the first of the library is
  taken). Between genes whose flanks the reads show, a new sequence is
  of the gene most of its reads were matched to (`place.rs`); of the
  alleles of a gene, the flanks have a say in which one a read is
  matched to and none in what the sequence is called. Rows that cannot be reported
  are removed before `count` and `ratio` are worked out, in the order
  of the chart of thresholds.

On a made-up plate of 90 donors and 314,160 reads over the V alleles of
KIARVA, with eight alleles that are not in the database, the run finds
every one of the eight in every donor that carries it, under one name
each; 0.11.0 found seven and gave one the name of a known allele. Of
the 2,277 alleles the donors carry, 2,265 are reported; eleven of the
other twelve have fewer than five reads that show them (`--min-count`),
and the twelfth is listed in `<output>.flank-split.tsv.gz`. One row is
no allele of its donor: a join of the donor's two alleles of a gene, in
six reads, which the plate holds as a PCR chimera. The evidence columns
say what it is (`relation` join of two, `carriers` 0, `evidence` 0),
and the export of the next step (`table to-fasta --min-donors 2`) leaves
it out. After that step, `search exact` and `analyze genotype` give the
true genotype for 1,429 of 1,440 pairs of donor and gene; the eleven
others lack an allele with fewer than five reads, or, once, with five
reads of which one differs in two bases beside the allele.

## Where the program came from

The first version (0.1.0) was a translation of
[immunediscover.jl](https://github.com/mashu/immunediscover.jl) into
Rust, and a harness ran 73 scenarios through both programs until the
outputs were the same. That was a way to start from something known,
not a goal. The faults found since have been mended whether or not the
original has them, and the two programs no longer write the same
tables. The harness, its reference values and its list of faults are
not part of this repository.

What comes from other programs today:

| From | What is used | What is not |
|---|---|---|
| immunediscover.jl | The pipeline: plates of indexed reads, exact search with flanks and heptamers, discovery against a database of alleles with the surroundings the reads show, names of new sequences by a hash of their bases (`_S`). | Its names of commands and options (until 0.6.0), and how any step is carried out where that was found to be wrong ([History](#history)). |
| usearch | In `preprocess merge-pairs`: the cut of the tail, the join, the qualities of a base seen twice, the defaults. | The search for the overlap ([Design rules](#layout)). |
| BLAST | The scores that place the gaps of an alignment shown to a person (2, -3, 5, 2) and the twelve columns of `search nearest --format blast`. `blastn` itself can still assign the reads of `discover alleles` (`--assign-with blast`, legacy). | Its choice of the best hit: the built-in aligner takes the fewest differences ([The built-in aligner](#the-built-in-aligner)). |
| CHMMera | The model of `analyze chimera` ([Design rules](#layout)). | Nothing known. |

A difference from one of these programs is no fault and an agreement no
proof. What is right is said by the tests, on made-up data whose truth
is known.

## The built-in aligner

`align/search.rs` finds the nearest subject of a read, in both
orientations. What "nearest" means is defined first and computed second:

- **The cost.** A subject is laid on a read in the way that costs
  least. Every difference (a mismatch, a base in a gap) costs the same
  (`Scoring::difference_cost`, 5), and where the read ends inside the
  subject, every base of the subject beyond it costs less than half a
  difference (`beyond_cost`, 2), so that a subject that fits is
  preferred to one that hangs over. The affine scores (those of
  `blastn`: 2, -3, 5, 2) decide only among the ways that cost the same,
  so that the bases of a gap lie together. An alignment therefore never
  shows more differences than the two sequences need, and the number of
  differences does not depend on the scores.
- **The nearest subject** is the one with the least cost per base;
  between equally near ones the longer subject wins, then the order of
  the database.
- **A match.** A subject matches when at least `min_coverage` of it
  lies inside the read and its differences are at most
  `1 - min_identity` of the bases that lie inside the read: with half
  of a subject beyond the read, half as many differences are allowed.
  Shares are worked out by `edits::share_of`, the one rounding rule of
  the program: the share to nine decimals, then whole numbers, so that
  `1 - 0.8` of 100 bases is 20 and not 19.
- **Chance.** Whatever the settings, a subject matches with at most
  `chance::limit_of(inside)` differences, `inside` being the bases of
  it that lie in the read ([Flanks](#flanks-in-discover-alleles) has
  the numbers). A subject of fewer than 15 bases matches nothing, not
  even unchanged (`Database::never_matched`). The rule is part of what
  a match is, not a filter behind the search: a match that chance gives
  must not be the nearest subject of a read and hide the allele the
  read holds (`a_match_that_chance_gives_does_not_hide_the_allele_of_
  the_read`).
- **A base that was not read** (`N`), in a read or in a subject, costs
  nothing: it is no difference and no agreement (`distance::same_base`,
  the one rule for every command). Every other letter agrees only with
  itself.

Finding the nearest subject takes few alignments:

- An Aho-Corasick automaton over all subjects and their reverse
  complements names the reads that hold a subject unchanged in one pass
  (`unchanged_subject`); nothing else is done for them.
- `align/seeds.rs`: 10-mer index over groups of subjects of one length
  within 8 mismatches of the first member; votes per group and diagonal,
  and the spread of voted diagonals (a read with an inserted or deleted
  stretch votes on two). A read whose best group shares less than half
  the words of an unchanged subject is voted again with every word.
- `align/edits.rs`: mismatch count with cutoff, and the least number of
  differences by furthest-reaching diagonals (Landau-Vishkin), with a
  limit and with subject bases allowed to lie beyond the read ends. The
  first member of a group is counted with `limit + radius`; if that
  fails, no member is within `limit`.
- `align/gotoh/`: the banded alignment that has the least cost, run
  for a subject that may be nearest with bases beyond the read, and
  once for the nearest subject to place its gaps. The band follows from
  the differences that are looked for: a path of a given cost cannot
  leave it, so nothing is repeated on suspicion. `align_core_between_flanks`
  is the alignment of `trim.rs`, with rules for what differs beside a
  core; it doubles its allowance until the cost it finds is within it.
- `align/search/fit.rs`: what makes a layout a match (`Fit`), asked by
  `search nearest`, by the assignment of reads and for the hits of BLAST.
- Subjects of fewer than 64 bases (`EVERY_DIAGONAL`: D and J alleles
  without flanks) are not left to words and are counted on every
  diagonal of every read. That costs time where reads hold none of
  them: 44,000 reads against the 12 J alleles of KIARVA take 1.2 s on
  four threads.

Looking for candidates by words is a heuristic, and the only one: a
subject of 64 bases or more that shares fewer than two words of ten
bases with a read (`MIN_VOTES`) is not looked at. One difference spoils
at most ten words, so a subject of `n` bases is found for certain with
up to `(n - 11) / 10` differences: 5 in 64 bases, 28 in 300, 32 in a V
allele with its flanks. That is more than `--max-distance` asks of any
preset. It is one or two differences fewer than `search nearest` allows
by default (0.9: 6 in 64 bases, 30 in 300): a read with just so many
differences, one in every ten bases from end to end, has no row (found
by the double check of 0.12.0 on designed reads; the guide said the
default was covered). Beyond the sure number a subject is found unless
its differences leave fewer than two words whole. Measured with substitutions at random places (2,000 reads each,
`--min-identity 0.5`), the share of reads that get no allele:

| Subject | 1 difference in 10 | 1 in 5 | 3 in 10 |
|---|---|---|---|
| 100 bases | 0.15 % | 9 % | 44 % |
| 300 bases | 0 | 0 | 5 % |

Everything after the candidates is exact, and so is everything for
subjects under 64 bases.

The tests hold each part against a plain dynamic programme written for
the test: the cost and the score of an alignment
(`cost_and_score_agree_with_the_plain_programme`), the counted
differences (`differences_agree_with_the_plain_dynamic_programme`), and
the nearest subject over every subject and both strands
(`the_nearest_allele_is_the_one_the_plain_programme_finds`;
`IMMUNEDISCOVER_STRESS=50000` runs it longer).

`discover alleles` uses the aligner by default (since 0.7.0). It turns
the hits into matches (`assign::matches::Match`), as the BLAST adapter
turns the rows of `blastn` into them (`assign::blast::matches_of_hits`),
so that everything after the assignment is the same code for both
aligners. Rows in the shape BLAST writes are made only for
`assigned-reads.tsv` under `--write-unfiltered`
(`assign::places::builtin_match_table`). BLAST is the legacy way: asking for it gives a warning
(`alleles::LEGACY_BLAST`), and `ki-check` uses the built-in aligner
unless told otherwise.

## Genome search

`search genome` replaces the former `search bwa`. `align/genome.rs` turns
the read search around: the candidates are indexed in both orientations
(the same 10-mer index over groups), and the genome is read one record at
a time (`io::fasta::FastaStream`) and cut into overlapping pieces that are
searched in parallel. A place is counted (`edits::differences`) where a
piece shares enough words with a group on neighbouring diagonals; only
words that do not overlap count. A candidate of 100 bases or more must
share three, because a dozen equal bases in a row is chance in three
billion; a shorter one has few words to lose and is counted where it
shares one. The records fall into classes, one per chromosome (read
from the names of the records, whatever the genome); per candidate the
nearest place of every class is kept and aligned at the end, and the
command writes the nearest of all and the nearest on another
chromosome. Candidates shorter than 30 bases are looked for unchanged
(Aho-Corasick).

What is known of a place is one type, `align/genome/nearness.rs`: its
differences, its bases that were not read (an N on either side), and the
length of the candidate. A place counts when the differences and the
unread bases together are at most `1 - min_identity` of the candidate
(`edits::share_of`): an unread base is not known to be equal. Held to
the differences alone, the edge of every stretch of N would be a place
without a difference for whatever shares ten bases with what stands
before it. Of two places the one is nearer where the smaller share of
the bases that were read differs. While places are looked for, an N is
handed to the count as a sign that equals nothing; where a stretch holds
one, the alignment tells the differences from the unread bases at once.

The alignment written out (`align/genome/aligned.rs`) is one with exactly
as many bases that are not equal as were counted, and among those the one
with the fewest differences, then the fewest bases without a partner,
then the fewest gaps, then the leftmost. The numbers in `genome_distance`
and `genome_unread` and the alignment in `genome_cigar` therefore always
agree.

A named genome is not read through. `io/twobit.rs` reads stretches of a
2bit file by ranges of bytes, from a disk or with `curl --range` from the
server: the index of the file, the head of a record, and the packed
bases of the stretch. Which stretches hold immunoglobulin genes is in
`commands/search/genome/regions.tsv`, built into the program. The table
is written by a tool of its own, which reads a whole genome once, keeps
every place that resembles a known allele (`GenomeSearch::keeping_every_place`)
and joins places within 200 000 bases of each other, with 20 000 bases
around them:

```
cargo genome-regions hg38.p14 https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/p14/hg38.p14.fa.gz regions.tsv web/db/kiarva/IGHV.fasta web/db/kiarva/IGHJ.fasta
```

A run takes about a minute per assembly. For a new assembly or patch
release, run it on the FASTA file of that release, put its rows into
`regions.tsv`, and add the assembly with the address of its 2bit file to
`KNOWN_GENOMES` (`source.rs`). The 2bit file must be the one of the same
release, so that the positions fit; a test checks that every known
assembly has its regions.

`commands/search/genome/source.rs` opens a file, the standard input, or
an address through `curl`; `chromosome.rs` reads the chromosome from
UCSC, NCBI and Ensembl headers. On a made-up genome of 200 million
bases in five records, with V alleles of KIARVA on one of them (0 to 3
differences from the candidates) and copies 15 % away on another, 130
V candidates take 2.0 s on four threads, and 33 candidates of 30 to 63
bases (J alleles and the long D alleles) 1.4 s. 0.11.0 took 1.5 s and
1.2 s: it asked three shared words of every candidate, which is why it
could miss a short candidate with a few differences. Against `bwa`
(measured with 0.6.0, on a genome of 220 million bases): `bwa` needed
3.5 minutes to index the genome and gave the same verdict and position
for every candidate it could map; it could not map a 17-base D gene.

`regions.tsv` was written by 0.9.0 and has not been written again
since: the stretches it names are those with immunoglobulin genes plus
20,000 bases around them, and the change of 0.12.0 can only add places
for short candidates, inside those stretches or outside them. A
candidate of under 100 bases whose nearest place lies outside the
stretches is found only when the whole genome is given as a file. D
alleles were not among the sequences the table was made with: the D
genes of the locus lie between its V and J genes and so inside, but
whether the orphan D genes elsewhere do was not looked at.

## Speed

Measured with 0.12.0 on four threads:

| Run | Reads | Time |
|---|---|---|
| `discover alleles -g V`, the example plate of the web app (92 donors, 561 alleles) | 43,891 | 1.0 s |
| `discover alleles -g V`, a made-up plate of 90 donors over the same alleles | 314,160 | 46 s (0.11.0, run beside it: 47 s) |

Of 46 s, learning the flanks and matching the reads take 11 s, cutting
the flanks off 7 s and the evidence columns 25 s (the run takes 21 s
with `--no-evidence`); the rest is reading the table and counting. On a
shared machine the time varies by several seconds between runs made at
different times: two versions are compared by running one after the
other. Reads that hold an allele with its flanks unchanged are named by
the automaton and cost almost nothing. Reads far from every allele cost
most, about 0.2 ms per read and thread, because every group that shares
words with them is counted up to the limit of differences; `discover
alleles --min-identity` (default 0.7) sets that limit.

The comparison with `blastn` below was measured with 0.7.0 on two cores
and has not been repeated: 281,000 reads, demultiplex 3.9 s, exact
search 1.1 to 1.4 s, heptamer 2.4 s, discovery with BLAST 57 s (48 s of
it inside `blastn`). Assignment of the reads in `discover alleles`:

| Plate | Reads | `blastn` | Built-in aligner |
|---|---|---|---|
| V, invented genes: 63 genes in 7 families, 256 alleles | 151 200 | 44 s | 4.0 s |
| D, invented genes: 25 genes of 11 to 37 bases | 96 000 | 187 s | 0.4 s |
| V, the human IGHV set enlarged to 1 300 alleles, a fifth of the reads 12 to 30 % away from every allele | 100 000 | 350 s | 91 s |

Since 0.12.0 the two aligners are not expected to give the same table:
the built-in aligner takes the fewest differences, `blastn` the highest
score, and a read that ends inside an allele is judged by the bases it
has.

### The alleles of KIARVA

`web/db/kiarva/` holds the alleles the page works with when none are
added: `IGHV.fasta`, `IGHD.fasta`, `IGHJ.fasta`, and `manifest.json` with
the version of KIARVA, the commit of its repository the data was taken
from, and the SHA-256 sums of its data table and of every file. The page
shows the version and names the files by it; a test holds the files
against the sums.

KIARVA keeps its data in the repository of its backend. The files are
made from the table there by the rule its download page uses for
"Genomic coding sequence" (every allele with its sequence, without the
names for sequences with flanks and without deleted genes, sorted by
name):

```
git clone https://github.com/ScilifelabDataCentre/kiarva-backend
scripts/update-kiarva.py kiarva-backend --check
scripts/update-kiarva.py kiarva-backend --data-version 1.0.0 --site-version 1.0.2
python3 scripts/make-example-plate.py
```

`--check` says whether KIARVA's table is still the one the files were
made from. The two versions stand in the [change log of
KIARVA](https://kiarva.scilifelab.se/changelog): the release in which
its data last changed, and the release the site is at. The example plate
is made from these alleles, so it is made again after an update; if an
allele the example uses is gone, its script says so.

The alleles are under KIARVA's licence for its data (CC BY-NC 4.0), not
under the licence of the program; `web/db/kiarva/README.md` says so
beside them.

### Regions for another kind of chain

`fasta regions` finds FR and CDR regions for `IGHV` alleles, and the page
marks them ([Regions](web-app.md#regions)). The rules are the same for
every variable domain; what differs between kinds of chain is where the
two cysteines and the tryptophan stand and how long FR3 is, and those
numbers are the rules of a chain in `src/seq/regions.rs`. A kind of
chain is added there once its numbers were held against alleles of that
kind:

```
node scripts/region-anchors.mjs IGKV.fasta
immunediscover fasta regions IGHV.fasta regions.tsv
```

The first prints, for the V alleles of a file, at which residue the
first cysteine stands, how far behind it the tryptophan follows and what
comes after it, how far the second cysteine is from the tryptophan and
how many residues follow it: counts only, no sequences. The second says
in how many alleles the regions are found with the rules of a chain the
program knows, and writes where they lie.

## Memory

No command holds the reads of a plate in memory. A command goes through
the table of reads in portions of 16 MB and keeps of every read only
what it counts. What a command needs at its highest point, on a plate of
1.77 million reads of about 350 bases (a table of 610 MB as text), and
what it needed while the commands still held the table, with the same
results byte for byte:

| Command | Table held | Now |
|---|---|---|
| `preprocess demultiplex` | 1.6 GB | 0.06 GB |
| `search exact` | 1.8 GB | 0.37 GB |
| `discover alleles` | 4.9 GB | 0.28 GB |
| `search heptamer` | 4.3 GB | 0.37 GB |
| `discover dgenes --max-reads 300000` | 0.96 GB | 0.15 GB |

How it is done:

- **A table is read block by block** (`io/tsv.rs`), 16 MB at a time, and
  never held as a file beside the table that comes out of it. Rows are
  told apart by line ends; from the first quote in a file on, the rest is
  read in one piece, because a quoted field may hold a line end.
  `for_each_piece` gives the rows of one block at a time and lets go of
  them.
- **`preprocess demultiplex` writes the table as it splits the reads**,
  50 000 reads at a time, and keeps the read lengths per well and the
  counts per donor for its messages.
- **`search exact`, `search heptamer` and `discover dgenes`** read the
  table twice (`Reads` in `seq/demux.rs`): once for the well, the donor
  and the expected errors of every read, 50 bytes per read, and once for
  the bases, a portion at a time. `search heptamer` keeps of every read
  that shows an allele where the allele and the heptamer lie (50 bytes),
  builds the table with one row per read 50 000 rows at a time, writes
  each piece and counts it into the summary. `discover dgenes` counts
  what it finds per donor and sequence while it scans.
- **`discover alleles`** (`alleles/plate.rs`, `alleles/assign/mod.rs`) goes
  through the table once to note well, donor and expected errors, 24
  bytes per read, and learns the flanks from the bases on the way. In
  the second pass every portion is aligned, joined with its matches,
  reduced to groups of identical segments, and let go of. Equal reads of
  a portion are aligned once. From portion to portion the matches of the
  first 100 000 different read sequences are kept, and after that the
  match of a sequence that is seen a second time, up to 500 000; a
  sequence is known by its MD5 sum, so the reads themselves are not kept.

`discover alleles` reads the whole table into memory, as before, in
three cases: with `--assign-with blast` and with `--write-unfiltered`,
which need every read at once, and when reads share a name, of which
only the first counts. The results are the same either way. A table is
also read whole when a name or a sequence is missing or is a number.

What still grows with a plate is the number of **different** sequences
in it, not the number of reads. `discover alleles` carries every
different segment of every donor through its steps, at about 3.4 kB
each: a plate of 196 000 reads that all differ needs 0.67 GB (1.0 GB
with the table held). On real plates most reads with a sequencing error are such
sequences of their own, so a plate of millions of reads may still need
gigabytes there. `/usr/bin/time -v` in front of a command prints what it
needed ("Maximum resident set size"). The `table` commands hold the
table they work on; they are meant for tables of results.

### The table of reads: blocked gzip with an index

`preprocess demultiplex` writes its table as blocked gzip (BGZF, the
format of `bgzip`; `io/bgzf.rs`): the text is cut into blocks of 65 280
bytes, and every block is a gzip member of its own. Any program that
reads gzip reads the file (`zcat`, `gzip -d`, R, Python, a spreadsheet).
Beside it stands `<table>.gz.gzi`, the index `bgzip -i` would write: for
every block, where it starts in the file and in the text. With it a part
of the table can be read without unpacking what stands before it; the
web app uses it to show rows from anywhere in a table of millions of
reads. The blocks are packed and unpacked on all cores. The file is
about a fifth larger than the same table as one gzip stream.

A table of reads from an earlier version, or one written by another
program as plain gzip or as text, is read as before.
