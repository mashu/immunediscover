# DNA from cell lines

This program reads genomic DNA. In the DNA of blood, saliva or tissue,
nearly every cell has both chromosomes as they were inherited, without
somatic mutations: a read holds one allele of one chromosome, and what a
donor shows is what the donor inherited. Everything in this guide takes
that for granted.

DNA from **lymphoblastoid cell lines**, such as those of the 1000 Genomes
Project, is different for the immunoglobulin loci. These lines are B
cells kept alive with the Epstein-Barr virus (they are not lymphomas). A
B cell has joined its gene segments, and a line that has been grown for
some weeks comes from one cell or a few
([Ryan and others 2006](https://doi.org/10.1038/labinvest.3700472)). What
that one cell lost, the whole line lacks.

## What is missing

On a chromosome that was joined, everything between the joined genes is
gone:

| Genes | What is lost |
|---|---|
| V genes | The joined one and those between it and the D genes (IGHV) or the J genes (IGKV, IGLV). |
| D genes | On a chromosome with V, D and J joined, the joined one and those between the joined V and J genes, which is all of them. On one with only D and J joined, those from the joined D gene to the J genes. |
| J genes | The joined one and those before it. |
| T cell receptor loci | Nothing: a B cell leaves them as they are. |

Lines of T cells or of leukaemias lose genes in the same way where they
have joined them. The light chain kappa can also lose more, by a further
join behind its J genes.

**A gene lost on one chromosome looks homozygous.** Only the allele of
the other chromosome is left, and nothing in the reads says that there
was a second one. In made-up plates of 48 lines this concerned about one
in five of the V genes of the heavy chain (405 of some 2,000), and most
of the D genes that were heterozygous in the donor.

**A gene lost on both chromosomes is missing**, as if the donor had
inherited no copy.

## What can be mutated

A line that comes from a B cell of the germinal centre, or from a memory
cell, can carry somatic mutations. They reach about a kilobase behind the
joined J gene
([Heltzel and others 2022](https://doi.org/10.4049/jimmunol.2101002)).
The joined V gene is mutated as well, but it has lost its recombination
signal, and primers that lie behind the V genes no longer read it. The J
genes that follow the joined one are read, and are within reach.

`discover alleles` then reports a mutated J gene as a new allele, and it is
one in the DNA. It is not inherited. In made-up plates such sequences
were seen in one line each, as every line mutates for itself. An allele
that is inherited is usually found in several donors, so ask for that:

```
immunediscover table to-fasta novel.tsv.gz novel.fasta --not-in IGHJ.fasta --min-donors 2
```

Confirm a new J allele that only cell lines show, and in few of them, in
other DNA.

## What the program says

`analyze genotype` and `analyze haplotypes` warn when donors lack three or
more genes in a row that other donors have, beginning with the gene next
to where segments are joined:

```
warning: 11 donors lack 3 or more genes in a row that other donors have, next to where gene segments are joined: IGHV genes in 11 donors, at most the 27 from IGHV6-1 to IGHV1-46. This is what is left of a locus in B cells, ...
```

Such a donor has lost these genes on both chromosomes: the donors without a
row for these genes in the table that the command read. No donor is named,
as messages are kept in the log. This is a sign for the whole plate and not
a list of the lines concerned: on made-up plates a fifth to two thirds of
the lines showed it for V genes, and fewer for D and J genes. The others had lost genes on one chromosome only, or fewer
than three, and nothing tells them from people who were born so. On
made-up plates of blood no donor showed it. It is looked for where the
names tell the order of the genes, in the three immunoglobulin loci.
Genes that more than two thirds of the donors lack are passed over.

## What to do with each result

| Result | With DNA of cell lines |
|---|---|
| Which alleles exist (`discover alleles`, `search exact`) | Good. What is found is there; take new J alleles with the care above. |
| Allele frequencies | Lower than they are in the people for the genes next to the join. Count only donors who have the gene, and expect too few heterozygous donors. |
| Genotypes | `heterozygous` holds. `homozygous` says only that the DNA has one allele. The column `copies` near 1 says that one chromosome has the gene, whether the other lost it or never had it. |
| Haplotypes | Not for the V genes next to the join, the D genes and the J genes. A lost gene is taken for one the chromosome never had, so there are more haplotypes and longer stretches than in the people. The search also takes far longer: minutes for a plate that takes seconds with blood. |
| T cell receptor genes | As with blood. |

A line that was grown for a short time is still a mixture of many B
cells. It loses less: with half of the cells of one clone, every lost
allele was still found in made-up plates, with half its reads.
