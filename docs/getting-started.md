# Getting started

## What you need

- The program: `immunediscover` (see [Installing](install.md)).
- For `discover alleles`: NCBI BLAST+ (`blastn` and `makeblastdb` on your
  `PATH`), unless you run it with `--assign-with builtin`.
- Your data: the FASTQ of a plate (one file, or two for a paired-end
  run), an index sheet, and a FASTA database of known alleles for each
  gene type. See [inputs](inputs.md).

## Getting help

Every command and sub-command explains itself with `--help`:

```
immunediscover --help
immunediscover discover alleles --help
```

If a command stops with an error, the message names the file or setting
and says what to correct; see [when a command stops](errors.md).

## A complete run for V genes

```
# 0. Paired-end run only: join the two reads of each pair into one read
immunediscover preprocess merge-pairs plate_R1.fastq.gz plate_R2.fastq.gz plate.fastq.gz

# 1. Split the plate into donors
immunediscover preprocess demultiplex plate.fastq.gz indices.tsv demux.tsv

# 2. Which known alleles does each donor carry?
immunediscover search exact demux.tsv.gz IGHV.fasta exact.tsv -g V

# 3. Which alleles are not in the database yet?
immunediscover discover alleles demux.tsv.gz IGHV.fasta novel.tsv -g V

# 4. Export the new alleles found in at least two donors
immunediscover table to-fasta novel.tsv.gz novel.fasta \
    --name-column allele_name --sequence-column aln_qseq --name-pattern "_S" --min-cases 2

# 5. Add them to the database and repeat step 2 with the larger database
immunediscover fasta merge IGHV_plus.fasta IGHV.fasta novel.fasta
immunediscover search exact demux.tsv.gz IGHV_plus.fasta exact_plus.tsv -g V

# 6. Genotype per donor
immunediscover analyze haplotype exact_plus.tsv.gz genotypes.tsv
```

For D and J genes, repeat steps 2 to 6 with the D or J database and
`-g D` or `-g J`.

### What to look at after each step

0. **Merging pairs.** A chart says how many pairs were merged and why
   the others were not, and a second one shows the lengths of the merged
   reads, which should be those of your amplicons
   ([reading the report](merge-pairs.md#reading-the-report)).
1. **Demultiplex.** A chart shows the reads per donor, and
   `demux.tsv.log` lists the number of reads per well. Donors with very
   few reads are marked `low` and will give weak results later.
2. **Exact search.** The table has one row per known allele per donor.
   `count` and `ratio` say how strongly the allele is supported; a
   chart of the reads per gene is shown (switch it off with `--no-plot`).
3. **Discovery.** A chart shows how many sequences each threshold left.
   Sort the table by `allele_name`. Names with `_S` are sequences
   not in the database. For each, read `db_distance`, `copies`,
   `evidence`, `donors`, `carriers` and `segregates`
   ([what they mean](evidence.md)).
4. **Export.** Open the FASTA and check the number of records against
   your expectations before adding them to the database.

## Where things are written

- Results go to the file you name; `.gz` is added where the table is
  compressed.
- `discover alleles` keeps its intermediate files in `.immunediscover/`
  (change with `--work-dir`). Deleting the folder is always safe; the next
  run is just slower.
- `immunediscover.log` in the folder you run the commands from records
  every run: the command, every message, and how it ended
  ([the log](commands.md#the-log-of-what-was-run)). Keep it with your
  results.

## Next

- [Input files](inputs.md)
- [All commands, options and output columns](commands.md)
- [`discover alleles` in depth](discover-alleles.md)
- [The evidence columns](evidence.md)
