// Haplotypes of stretches of neighbouring genes, as `analyze haplotypes`
// wrote them: its table of haplotypes, one row per haplotype and gene,
// its table of blocks, its table of the alleles that lie together two
// at a time, and its table of the alleles of one gene seen in the same
// donors. Nothing is worked out here; the tables are put back together.
// Nothing here needs a page.

import { numberOf, records } from './tables.js';

/**
 * The stretches of the table, along the loci:
 * `[{ id, locus, genes, accounted, haplotypes }]`.
 *
 * `genes` are the genes of the stretch in their order along the
 * chromosome, `accounted` the share of the chromosomes its common
 * haplotypes account for. `haplotypes` are
 * `{ id, chromosomes, frequency, donors, donorsSure, common, alleles }`,
 * the one on most chromosomes first; `alleles` has the allele of every
 * gene of the stretch, in the order of `genes`, and `''` where the
 * chromosome has no allele of the gene.
 */
export function stretchesOf(table) {
  const stretches = new Map();
  for (const row of records(table, ['locus', 'stretch_id', 'stretch_accounted', 'haplotype_id', 'chromosomes', 'frequency', 'donors', 'donors_sure', 'support', 'common', 'gene', 'gene_at', 'allele'])) {
    if (!row.stretch_id) continue;
    if (!stretches.has(row.stretch_id)) stretches.set(row.stretch_id, { id: numberOf(row.stretch_id), locus: row.locus || null, places: new Map(), accounted: numberOf(row.stretch_accounted), found: new Map() });
    const stretch = stretches.get(row.stretch_id);
    stretch.places.set(row.gene, numberOf(row.gene_at));
    if (!stretch.found.has(row.haplotype_id)) {
      stretch.found.set(row.haplotype_id, {
        id: numberOf(row.haplotype_id), chromosomes: numberOf(row.chromosomes), frequency: numberOf(row.frequency),
        donors: numberOf(row.donors), donorsSure: numberOf(row.donors_sure), support: row.support ?? null, common: row.common === 'true', of: new Map(),
      });
    }
    stretch.found.get(row.haplotype_id).of.set(row.gene, row.allele ?? '');
  }
  return [...stretches.values()].map(({ places, found, ...stretch }) => {
    const genes = [...places].sort(([, a], [, b]) => a - b).map(([gene]) => gene);
    return {
      ...stretch,
      genes,
      haplotypes: [...found.values()].sort((a, b) => a.id - b.id).map(({ of, ...haplotype }) => ({ ...haplotype, alleles: genes.map((gene) => of.get(gene) ?? '') })),
    };
  }).sort((a, b) => a.id - b.id);
}

/**
 * For every gene of a stretch, its alleles by the chromosomes that carry
 * them in the common haplotypes, the most carried first: `[[allele, ...]]`
 * in the order of the genes. The view gives the first of a gene one look
 * and the others another, so that the versions of a stretch stand apart.
 */
export function allelesByGene(stretch) {
  return stretch.genes.map((_, at) => {
    const carried = new Map();
    for (const haplotype of stretch.haplotypes) {
      if (!haplotype.common) continue;
      carried.set(haplotype.alleles[at], (carried.get(haplotype.alleles[at]) ?? 0) + haplotype.chromosomes);
    }
    return [...carried].sort(([a, x], [b, y]) => y - x || a.localeCompare(b, 'en', { numeric: true })).map(([allele]) => allele);
  });
}

/**
 * The alleles that lie together on a chromosome, two at a time, as the
 * command wrote them with `--pairs-output`:
 * `[{ stretch, a, b, chromosomesA, chromosomesB, both, expected, aWithB, bWithA, donorsBoth, donorsSure, aComesWithB, bComesWithA, support }]`.
 *
 * `a` and `b` are `{ gene, allele }`, with `''` for no allele of the
 * gene. `both` are the chromosomes with both, `expected` those there
 * would be if the two had nothing to do with each other, `aWithB` the
 * share of the chromosomes with `a` that have `b` as well. `donorsBoth`
 * are the donors in whom both are seen (`null` where one is no allele),
 * `donorsSure` those in whom the two are sure to be on one chromosome.
 * `aComesWithB`: nearly all chromosomes with `a` carry `b`, and far more
 * than chance brings about, as the command decided; `support`: how well
 * the donors support that the two are on one chromosome (`strong`,
 * `moderate` or `weak`).
 */
export function togetherOf(table) {
  return records(table, ['stretch_id', 'gene_a', 'allele_a', 'gene_b', 'allele_b', 'chromosomes_a', 'chromosomes_b', 'chromosomes_both', 'chromosomes_both_expected', 'a_with_b', 'b_with_a', 'donors_both', 'donors_sure', 'a_comes_with_b', 'b_comes_with_a', 'support'])
    .filter((row) => row.stretch_id && row.gene_a && row.gene_b)
    .map((row) => ({
      stretch: numberOf(row.stretch_id),
      a: { gene: row.gene_a, allele: row.allele_a ?? '' },
      b: { gene: row.gene_b, allele: row.allele_b ?? '' },
      chromosomesA: numberOf(row.chromosomes_a),
      chromosomesB: numberOf(row.chromosomes_b),
      both: numberOf(row.chromosomes_both),
      expected: numberOf(row.chromosomes_both_expected),
      aWithB: numberOf(row.a_with_b),
      bWithA: numberOf(row.b_with_a),
      donorsBoth: numberOf(row.donors_both),
      donorsSure: numberOf(row.donors_sure),
      aComesWithB: row.a_comes_with_b === 'true',
      bComesWithA: row.b_comes_with_a === 'true',
      support: row.support ?? null,
    }));
}

/**
 * What lies on the chromosomes with one allele of a stretch:
 * `{ chromosomes, genes: [{ gene, alleles }] }`, or `null` when the
 * pairs say nothing of it.
 *
 * `chromosomes` are the chromosomes with the allele. `genes` are the
 * other genes of the stretch in their order, each with the alleles found
 * on those chromosomes, the one on most of them first:
 * `{ allele, both, share, expected, donorsBoth, donorsSure, support }`, where
 * `share` is the share of the chromosomes with the chosen allele that
 * have this one as well.
 */
export function besideOf(pairs, stretch, gene, allele) {
  const beside = new Map();
  let chromosomes = null;
  for (const pair of pairs) {
    if (pair.stretch !== stretch.id) continue;
    const first = pair.a.gene === gene && pair.a.allele === allele;
    const second = pair.b.gene === gene && pair.b.allele === allele;
    if (!first && !second) continue;
    const other = first ? pair.b : pair.a;
    chromosomes = first ? pair.chromosomesA : pair.chromosomesB;
    if (!beside.has(other.gene)) beside.set(other.gene, []);
    beside.get(other.gene).push({ allele: other.allele, both: pair.both, share: first ? pair.aWithB : pair.bWithA, expected: pair.expected, donorsBoth: pair.donorsBoth, donorsSure: pair.donorsSure, support: pair.support });
  }
  if (chromosomes === null) return null;
  return {
    chromosomes,
    genes: stretch.genes.filter((other) => beside.has(other)).map((other) => ({
      gene: other,
      alleles: beside.get(other).sort((x, y) => y.both - x.both || x.allele.localeCompare(y.allele, 'en', { numeric: true })),
    })),
  };
}

/**
 * The blocks, alleles of different genes that are inherited together, as
 * the command wrote them with `--blocks-output`: a `Map` from the number
 * of a stretch to its blocks, the one on most chromosomes first:
 * `[{ id, chromosomes, donorsSure, support, alleles: [{ gene, allele }] }]`.
 * `alleles` stand in the order of the genes; `''` is no allele of the
 * gene. `donorsSure` are the donors in whom one chromosome is sure to
 * carry all of them, and `support` what the command makes of that
 * number (`strong`, `moderate` or `weak`).
 */
export function blocksOf(table) {
  const stretches = new Map();
  for (const row of records(table, ['stretch_id', 'block_id', 'chromosomes', 'donors_sure', 'support', 'gene', 'gene_at', 'allele'])) {
    if (!row.stretch_id || !row.block_id || !row.gene) continue;
    const stretch = numberOf(row.stretch_id);
    if (!stretches.has(stretch)) stretches.set(stretch, new Map());
    const blocks = stretches.get(stretch);
    if (!blocks.has(row.block_id)) blocks.set(row.block_id, { id: numberOf(row.block_id), chromosomes: numberOf(row.chromosomes), donorsSure: numberOf(row.donors_sure), support: row.support ?? null, of: [] });
    blocks.get(row.block_id).of.push({ gene: row.gene, allele: row.allele ?? '', at: numberOf(row.gene_at) });
  }
  return new Map([...stretches].map(([stretch, blocks]) => [stretch, [...blocks.values()]
    .sort((a, b) => a.id - b.id)
    .map(({ of, ...block }) => ({ ...block, alleles: of.sort((a, b) => a.at - b.at).map(({ gene, allele }) => ({ gene, allele })) }))]));
}

/**
 * The alleles of one gene that are seen in the same donors, as the
 * command wrote them with `--same-gene-output`:
 * `[{ gene, a, b, donorsA, donorsB, both, expected, q, often }]`, the
 * pairs least explained by chance first. `often`: in the same donors
 * more often than chance brings about, as the command decided.
 */
export function sameGeneOf(table) {
  return records(table, ['gene', 'allele_a', 'allele_b', 'donors_a', 'donors_b', 'donors_both', 'donors_both_expected', 'q_value', 'more_than_chance'])
    .filter((row) => row.allele_a && row.allele_b)
    .map((row) => ({
      gene: row.gene, a: row.allele_a, b: row.allele_b,
      donorsA: numberOf(row.donors_a), donorsB: numberOf(row.donors_b), both: numberOf(row.donors_both),
      expected: numberOf(row.donors_both_expected), q: numberOf(row.q_value), often: row.more_than_chance === 'true',
    }))
    .sort((x, y) => (x.q ?? 1) - (y.q ?? 1) || x.a.localeCompare(y.a, 'en', { numeric: true }));
}
