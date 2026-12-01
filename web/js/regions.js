// Framework and complementarity-determining regions of V alleles.
//
// Where the regions of an allele lie cannot be told from its bases alone.
// It is told by a sequence with IMGT gaps: there every base stands at its
// IMGT position, and the regions are ranges of positions that are the
// same for every V gene. The page takes the regions from a FASTA file
// with IMGT gaps (dots) that the user adds. An allele that is not in that
// file takes the numbering of another allele of its gene, laid beside it.

/** The regions of a V-REGION, in IMGT positions of bases. */
export const V_REGIONS = [
  { name: 'FR1', from: 1, to: 78, cdr: false },
  { name: 'CDR1', from: 79, to: 114, cdr: true },
  { name: 'FR2', from: 115, to: 165, cdr: false },
  { name: 'CDR2', from: 166, to: 195, cdr: true },
  { name: 'FR3', from: 196, to: 312, cdr: false },
  { name: 'CDR3', from: 313, to: Infinity, cdr: true },
];

/** The region an IMGT position lies in. */
export const regionAt = (position) => (position ? V_REGIONS.find((region) => position >= region.from && position <= region.to) ?? null : null);

/** The IMGT codon (amino acid position) an IMGT base position belongs to. */
export const codonAt = (position) => Math.ceil(position / 3);

const GAP = /[.\-]/;

/** Whether the text of a FASTA file holds sequences with IMGT gaps. */
export function looksGapped(text) {
  let withGaps = 0;
  let lines = 0;
  for (const line of text.split('\n')) {
    if (line.startsWith('>') || line.trim() === '') continue;
    lines += 1;
    if (line.includes('.')) withGaps += 1;
    if (lines >= 400) break;
  }
  return withGaps > 0;
}

/**
 * The gapped sequences of a FASTA text by allele name. IMGT writes the
 * name as the second field of the header (`>M99641|IGHV1-18*01|Homo…`);
 * elsewhere it is the first word.
 */
export function readGapped(text) {
  const sequences = new Map();
  let name = null;
  for (const line of text.split('\n')) {
    const trimmed = line.trim();
    if (trimmed.startsWith('>')) {
      const header = trimmed.slice(1);
      const fields = header.split('|');
      name = (fields.length > 1 ? fields[1] : header.split(/\s+/)[0]).trim();
      if (name) sequences.set(name, '');
    } else if (name && trimmed !== '') sequences.set(name, sequences.get(name) + trimmed.toUpperCase());
  }
  return sequences;
}

/** The gene of an allele name: "IGHV1-2*01_S5145" gives "IGHV1-2". */
export const geneOf = (allele) => allele.split('*')[0];

/**
 * The gapped sequence to number an allele by: its own, or that of
 * another allele of its gene (the first by name). `{ name, gapped }`,
 * or `null`.
 */
export function gappedFor(allele, gappedSequences) {
  if (gappedSequences.has(allele)) return { name: allele, gapped: gappedSequences.get(allele) };
  const base = allele.replace(/_S\d+$/, '');
  if (gappedSequences.has(base)) return { name: base, gapped: gappedSequences.get(base) };
  const gene = geneOf(allele);
  const others = [...gappedSequences.keys()].filter((name) => geneOf(name) === gene).sort((a, b) => a.localeCompare(b, 'en', { numeric: true }));
  return others.length > 0 ? { name: others[0], gapped: gappedSequences.get(others[0]) } : null;
}

/**
 * Lay two sequences beside each other where they overlap: either may
 * start or end before the other. Returns the pairs `[i, j]` of positions
 * (from 0) that stand in one column, and how many of them agree.
 */
export function overlap(a, b) {
  const MATCH = 2;
  const MISMATCH = -3;
  const GAP_COST = -4;
  const width = b.length + 1;
  const score = new Int32Array((a.length + 1) * width);
  for (let i = 1; i <= a.length; i++) {
    for (let j = 1; j <= b.length; j++) {
      score[i * width + j] = Math.max(
        score[(i - 1) * width + j - 1] + (a[i - 1] === b[j - 1] ? MATCH : MISMATCH),
        score[(i - 1) * width + j] + GAP_COST,
        score[i * width + j - 1] + GAP_COST,
      );
    }
  }
  // The best end: in the last row or the last column.
  let [bestI, bestJ] = [a.length, b.length];
  for (let j = 0; j <= b.length; j++) if (score[a.length * width + j] > score[bestI * width + bestJ]) [bestI, bestJ] = [a.length, j];
  for (let i = 0; i <= a.length; i++) if (score[i * width + b.length] > score[bestI * width + bestJ]) [bestI, bestJ] = [i, b.length];
  const pairs = [];
  let same = 0;
  let [i, j] = [bestI, bestJ];
  while (i > 0 && j > 0) {
    const here = score[i * width + j];
    if (here === score[(i - 1) * width + j - 1] + (a[i - 1] === b[j - 1] ? MATCH : MISMATCH)) {
      if (a[i - 1] === b[j - 1]) same += 1;
      pairs.push([--i, --j]);
    } else if (here === score[(i - 1) * width + j] + GAP_COST) i -= 1;
    else j -= 1;
  }
  return { pairs: pairs.reverse(), same };
}

/**
 * The IMGT position of every base of `sequence`, taken from a gapped
 * sequence of the same or a near allele: a list as long as `sequence`,
 * with `null` where no position can be given. `null` altogether when the
 * two do not belong together (fewer than four in five bases agree).
 */
export function numbering(sequence, gapped) {
  const positions = [];
  let plain = '';
  for (let at = 0; at < gapped.length; at++) {
    if (GAP.test(gapped[at])) continue;
    plain += gapped[at];
    positions.push(at + 1);
  }
  const { pairs, same } = overlap(plain, sequence.toUpperCase());
  if (pairs.length === 0 || same < 0.8 * Math.min(plain.length, sequence.length)) return null;
  const numbers = new Array(sequence.length).fill(null);
  for (const [i, j] of pairs) numbers[j] = positions[i];
  return numbers;
}

/** The regions as stretches of a numbered sequence: `[{ region, from, to }]` in positions of the sequence, from 1. */
export function stretches(numbers) {
  const found = [];
  let last = null;
  numbers.forEach((position, index) => {
    // A base without a position of its own (an insertion) belongs to the region around it.
    const region = regionAt(position) ?? last?.region ?? null;
    if (!region) return;
    if (last && last.region === region && last.to === index) last.to = index + 1;
    else {
      last = { region, from: index + 1, to: index + 1 };
      found.push(last);
    }
  });
  return found;
}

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

/**
 * What a changed base does to the protein: `{ codon, from, to, bases }`
 * with the IMGT codon number, the amino acids before and after, and the
 * codons. `null` where the reading frame is not known or the codon is
 * not whole in the sequence.
 */
export function aminoAcidChange(sequence, numbers, position, newBase) {
  const imgt = numbers?.[position - 1];
  if (!imgt) return null;
  const codon = codonAt(imgt);
  // The three bases of the codon, by their IMGT positions.
  const indexes = [0, 1, 2].map((offset) => numbers.indexOf(3 * (codon - 1) + 1 + offset));
  if (indexes.some((index) => index < 0)) return null;
  const before = indexes.map((index) => sequence[index]).join('').toUpperCase();
  const after = indexes.map((index) => (index === position - 1 ? newBase : sequence[index])).join('').toUpperCase();
  const [from, to] = [aminoAcid(before), aminoAcid(after)];
  if (!from || !to) return null;
  return { codon, from, to, bases: [before, after] };
}
