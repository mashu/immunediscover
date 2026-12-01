// Where genes lie along their locus, as far as their names tell.
//
// The page has no map of any locus. The names of immunoglobulin V genes
// carry their place, though: the number after the hyphen counts the genes
// from the constant end of the locus (IGHV6-1 is the V gene nearest to
// the D genes, IGHV3-74 one of the farthest). T cell receptor V genes are
// numbered by family along the locus, D and J genes in their order. That
// is enough to lay genes side by side roughly as on the chromosome. Genes
// found later were named after a neighbour (IGHV3-30-3 lies beside
// IGHV3-30); the two names that mislead are listed below.

import { geneOf } from './regions.js';

/** Genes of the heavy chain locus that do not lie where their number says. */
const MOVED = {
  // In the stretch some chromosomes carry in place of IGHV3-9 and IGHV1-8.
  'IGHV3-64D': 10.2,
  // In the stretch some chromosomes carry between IGHV4-39 and IGHV3-38.
  'IGHV3-43D': 38.25,
};

const SEGMENTS = { V: 0, D: 1, J: 2, C: 3 };
const SEGMENT_NAMES = { V: 'V genes', D: 'D genes', J: 'J genes', C: 'C genes' };

/**
 * The place of a gene: `{ locus, segment, key }`, or `null` when the name
 * tells none. Genes of one locus sort along the chromosome by `key`, from
 * the V genes farthest from the constant genes to the J genes.
 */
export function placeOf(name) {
  const gene = geneOf(name);
  const parts = /^(IG|TR)([A-Z])([VDJC])(.*)$/.exec(gene);
  if (!parts || /\/OR/.test(gene)) return null;
  const locus = parts[1] + parts[2];
  const segment = parts[3];
  const rest = parts[4];
  const at = (...key) => ({ locus, segment, key: [SEGMENTS[segment], ...key] });

  if (segment === 'V' && parts[1] === 'IG') {
    // family, D for the far copy of the kappa locus, place, a later
    // neighbour, D for a second copy: 3-23, 1D-39, 3-30-3, 1-69D.
    const numbers = /^(\d+)(D?)-(\d+)(?:-(\d+))?(D?)$/.exec(rest);
    if (!numbers) return null;
    const far = numbers[2] === 'D';
    const place = MOVED[gene] ?? Number(numbers[3]) + Number(numbers[4] ?? 0) / 100 + (numbers[5] ? 0.005 : 0);
    // The far kappa genes are a mirrored copy of the near ones: they come
    // first, from the lowest number to the highest.
    if (locus === 'IGK' && far) return at(0, place, Number(numbers[1]));
    return at(1, -place, Number(numbers[1]));
  }
  if (segment === 'D' && parts[1] === 'IG') {
    // IGHD3-10: the tenth D gene.
    const numbers = /^(\d+)-(\d+)/.exec(rest);
    if (numbers) return at(Number(numbers[2]), Number(numbers[1]));
  }
  // T cell receptor genes, and J genes: numbered along the locus.
  const numbers = /^(\d+)(?:-(\d+))?/.exec(rest);
  if (!numbers) return null;
  return at(Number(numbers[1]), Number(numbers[2] ?? 0));
}

function compareKeys(a, b) {
  for (let i = 0; i < Math.max(a.length, b.length); i += 1) {
    const difference = (a[i] ?? 0) - (b[i] ?? 0);
    if (difference !== 0) return difference;
  }
  return 0;
}

/**
 * Lay genes out along their loci:
 * `[{ locus, genes: [{ gene, segment, at }] }]`, the genes of every locus
 * in their order, with `at` their rank in the locus. Genes whose names
 * tell no place come last, under the locus `null`, in the order of their
 * names.
 */
export function alongLoci(genes) {
  const loci = new Map();
  const unplaced = [];
  for (const gene of new Set(genes)) {
    const place = placeOf(gene);
    if (!place) {
      unplaced.push({ gene, segment: null });
      continue;
    }
    if (!loci.has(place.locus)) loci.set(place.locus, []);
    loci.get(place.locus).push({ gene, segment: place.segment, key: place.key });
  }
  const byName = (a, b) => a.gene.localeCompare(b.gene, 'en', { numeric: true });
  const laid = [...loci].sort(([a], [b]) => a.localeCompare(b)).map(([locus, list]) => ({
    locus,
    genes: list.sort((a, b) => compareKeys(a.key, b.key) || byName(a, b)).map(({ gene, segment }, at) => ({ gene, segment, at })),
  }));
  if (unplaced.length > 0) laid.push({ locus: null, genes: unplaced.sort(byName).map((entry, at) => ({ ...entry, at })) });
  return laid;
}

/** "V genes" for "V". */
export const segmentName = (segment) => SEGMENT_NAMES[segment] ?? '';
