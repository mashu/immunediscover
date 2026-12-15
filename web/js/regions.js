// Framework and complementarity-determining regions of V alleles, as
// `fasta regions` writes them, and the amino acid of a codon.
//
// The program finds the regions in the allele itself, from its two
// conserved cysteines and the tryptophan, and writes a table with one row
// per allele: `allele_name`, `chain` (the kind of chain, when regions are
// known for it), `regions_found_in` (the allele they were found in: the
// allele itself or another of its gene with as many bases) and the first
// and last base of FR1, CDR1, FR2, CDR2, FR3 and CDR3. Here that table is
// read.

import { numberOf, records } from './tables.js';

const REGIONS = ['FR1', 'CDR1', 'FR2', 'CDR2', 'FR3', 'CDR3'];

/**
 * The table of `fasta regions` by allele: `Map(name -> { chain, by,
 * regions })`. `chain` is null for an allele of a kind of chain whose
 * regions are not known; `by` and `regions` are null when none were
 * found. `regions` are `[{ name, cdr, from, to }]` in bases of the
 * allele, from 1.
 */
export function regionsRead(table) {
  const wanted = ['allele_name', 'chain', 'regions_found_in', ...REGIONS.flatMap((name) => [`${name.toLowerCase()}_first`, `${name.toLowerCase()}_last`])];
  const read = new Map();
  for (const row of records(table, wanted)) {
    if (!row.allele_name) continue;
    const regions = REGIONS
      .map((name) => ({ name, cdr: name.startsWith('CDR'), from: numberOf(row[`${name.toLowerCase()}_first`]), to: numberOf(row[`${name.toLowerCase()}_last`]) }))
      .filter((region) => region.from !== null && region.to !== null);
    const found = Boolean(row.regions_found_in) && regions.length > 0;
    read.set(row.allele_name, { chain: row.chain || null, by: found ? row.regions_found_in : null, regions: found ? regions : null });
  }
  return read;
}

/**
 * The regions to mark an allele with: `{ regions, by }`, where `by` names
 * the allele they were found in. `null` when the table has none for it.
 * `read` is what `regionsRead` gives.
 */
export function regionsFor(name, read) {
  const entry = read?.get(name);
  return entry?.regions ? { regions: entry.regions, by: entry.by } : null;
}

/** Whether regions are known for the kind of chain of an allele, as the table says. */
export const chainKnown = (name, read) => Boolean(read?.get(name)?.chain);

/** The gene of an allele name: "IGHV1-2*01_S5145" gives "IGHV1-2". */
export const geneOf = (allele) => allele.split('*')[0];

const CODE = {
  TTT: 'Phe', TTC: 'Phe', TTA: 'Leu', TTG: 'Leu', CTT: 'Leu', CTC: 'Leu', CTA: 'Leu', CTG: 'Leu',
  ATT: 'Ile', ATC: 'Ile', ATA: 'Ile', ATG: 'Met', GTT: 'Val', GTC: 'Val', GTA: 'Val', GTG: 'Val',
  TCT: 'Ser', TCC: 'Ser', TCA: 'Ser', TCG: 'Ser', CCT: 'Pro', CCC: 'Pro', CCA: 'Pro', CCG: 'Pro',
  ACT: 'Thr', ACC: 'Thr', ACA: 'Thr', ACG: 'Thr', GCT: 'Ala', GCC: 'Ala', GCA: 'Ala', GCG: 'Ala',
  TAT: 'Tyr', TAC: 'Tyr', TAA: 'stop', TAG: 'stop', CAT: 'His', CAC: 'His', CAA: 'Gln', CAG: 'Gln',
  AAT: 'Asn', AAC: 'Asn', AAA: 'Lys', AAG: 'Lys', GAT: 'Asp', GAC: 'Asp', GAA: 'Glu', GAG: 'Glu',
  TGT: 'Cys', TGC: 'Cys', TGA: 'stop', TGG: 'Trp', CGT: 'Arg', CGC: 'Arg', CGA: 'Arg', CGG: 'Arg',
  AGT: 'Ser', AGC: 'Ser', AGA: 'Arg', AGG: 'Arg', GGT: 'Gly', GGC: 'Gly', GGA: 'Gly', GGG: 'Gly',
};

/** The amino acid of a codon, or `null` for anything but three of A, C, G, T. */
export const aminoAcid = (codon) => CODE[codon.toUpperCase()] ?? null;

/** The region a base of the allele lies in (position from 1). */
export const regionAt = (regions, position) => (regions && position ? regions.find((region) => position >= region.from && position <= region.to) ?? null : null);

/** The codon a base belongs to, counted from the first base of the allele. */
export const codonAt = (position) => Math.ceil(position / 3);
