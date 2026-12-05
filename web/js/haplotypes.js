// Haplotypes of stretches of neighbouring genes, as `analyze haplotypes`
// wrote them: one row of its table per haplotype and gene. Nothing is
// worked out here; the table is put back together. Nothing here needs a
// page.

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
  for (const row of records(table, ['locus', 'stretch_id', 'stretch_accounted', 'haplotype_id', 'chromosomes', 'frequency', 'donors', 'donors_sure', 'common', 'gene', 'gene_at', 'allele'])) {
    if (!row.stretch_id) continue;
    if (!stretches.has(row.stretch_id)) stretches.set(row.stretch_id, { id: numberOf(row.stretch_id), locus: row.locus || null, places: new Map(), accounted: numberOf(row.stretch_accounted), found: new Map() });
    const stretch = stretches.get(row.stretch_id);
    stretch.places.set(row.gene, numberOf(row.gene_at));
    if (!stretch.found.has(row.haplotype_id)) {
      stretch.found.set(row.haplotype_id, {
        id: numberOf(row.haplotype_id), chromosomes: numberOf(row.chromosomes), frequency: numberOf(row.frequency),
        donors: numberOf(row.donors), donorsSure: numberOf(row.donors_sure), common: row.common === 'true', of: new Map(),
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
