// Framework and complementarity-determining regions of V alleles, found
// in the allele itself.
//
// Every variable domain has three residues that hold it together: a
// cysteine in each of its two sheets, joined by a disulphide bond, and a
// tryptophan packed against that bond. The regions lie at fixed distances
// from them, so they can be found by reading the allele in codons from
// its first base and counting from these residues. Nothing is aligned to
// a numbered template and no gap is put into a sequence.
//
// The boundaries are the structural ones of North, Lehmann and Dunbrack
// (J Mol Biol 406:228, 2011):
//
//   FR1    up to and including the first cysteine
//   CDR1   between the first cysteine and the tryptophan
//   FR2    the tryptophan and the 13 residues after it
//   CDR2   from there to FR3
//   FR3    a number of residues that is the same for a kind of chain,
//          ending with the second cysteine
//   CDR3   after the second cysteine
//
// What differs between kinds of chain is where the residues are looked
// for and how long FR3 is (`CHAINS`). A kind of chain is listed here once
// its numbers were held against alleles of that kind.

/**
 * Where the three residues stand and how long FR3 is, per kind of chain.
 * Places are residues counted from 1.
 */
export const CHAINS = {
  // Checked on the 561 IGHV alleles of KIARVA 1.0.0: found in 544, with
  // CDR1 of 13 to 15 and CDR2 of 9 to 12 residues; the others have one
  // of the residues changed or a shifted reading frame.
  IGH: {
    /** The first cysteine stands at one of these places. */
    firstCys: [20, 24],
    /** The tryptophan follows the first cysteine at this distance, and one of these residues follows it. */
    trpAfterCys: [13, 18],
    afterTrp: 'VIAF',
    /** The second cysteine follows the tryptophan at this distance. */
    cysAfterTrp: [55, 68],
    /** Residues of FR2, the tryptophan included. */
    fr2: 14,
    /** Residues of FR3, the second cysteine included. */
    fr3: 37,
    /**
     * Seven residues into FR3 stands a residue followed by one of the
     * first set and one of the second (Arg-Val-Thr, Arg-Phe-Thr, ...). An
     * allele that lost or gained residues in FR3 is told by them, so that
     * the end of its CDR2 stays where it is.
     */
    landmark: { into: 7, then: ['VFLI', 'TV'] },
    cdr1: [11, 17],
    cdr2: [7, 14],
  },
};

/** The kind of chain of a V allele by its name ("IGHV1-69*01" gives "IGH"), if regions are known for it. */
export function chainOf(name) {
  const found = /^(IG[HKL]|TR[ABGD])V/i.exec(name ?? '');
  const chain = found ? found[1].toUpperCase() : null;
  return chain && CHAINS[chain] ? chain : null;
}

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

const LETTER = {
  Ala: 'A', Arg: 'R', Asn: 'N', Asp: 'D', Cys: 'C', Gln: 'Q', Glu: 'E', Gly: 'G', His: 'H', Ile: 'I',
  Leu: 'L', Lys: 'K', Met: 'M', Phe: 'F', Pro: 'P', Ser: 'S', Thr: 'T', Trp: 'W', Tyr: 'Y', Val: 'V', stop: '*',
};

/** The amino acid of a codon, or `null` for anything but three of A, C, G, T. */
export const aminoAcid = (codon) => CODE[codon.toUpperCase()] ?? null;

/** A sequence read in codons from its first base, one letter per residue ("X" for a codon that is none). */
export function translate(sequence) {
  let protein = '';
  for (let at = 0; at + 3 <= sequence.length; at += 3) protein += LETTER[aminoAcid(sequence.slice(at, at + 3))] ?? 'X';
  return protein;
}

/**
 * The three residues of a protein that the regions are counted from:
 * `{ cys1, trp, cys2 }`, places from 1, or `null` when one is not where
 * the kind of chain has it.
 */
export function anchorsOf(protein, rules) {
  const at = (place) => protein[place - 1];
  const places = ([from, to], offset = 0) => {
    const list = [];
    for (let place = from + offset; place <= Math.min(to + offset, protein.length); place++) list.push(place);
    return list;
  };
  const cys1 = places(rules.firstCys).filter((place) => at(place) === 'C')[0];
  if (!cys1) return null;
  // A tryptophan may also stand in CDR1; the one that starts FR2 is the last.
  const trp = places(rules.trpAfterCys, cys1).filter((place) => at(place) === 'W' && rules.afterTrp.includes(at(place + 1) ?? '')).pop();
  if (!trp) return null;
  const cysteines = places(rules.cysAfterTrp, trp).filter((place) => at(place) === 'C');
  // The second cysteine follows a tyrosine, rarely a phenylalanine or histidine.
  const cys2 = cysteines.filter((place) => 'YFH'.includes(at(place - 1))).pop() ?? cysteines.pop();
  return cys2 ? { cys1, trp, cys2 } : null;
}

/**
 * The regions of a V allele: `[{ name, cdr, from, to }]` in bases of the
 * sequence, from 1. `null` when the three residues are not found in it,
 * more than one stop stands between them, or a region would be longer or
 * shorter than any of its kind.
 */
export function regionsOf(sequence, chain) {
  const rules = CHAINS[chain];
  if (!rules || !sequence) return null;
  const protein = translate(sequence.toUpperCase());
  const anchors = anchorsOf(protein, rules);
  if (!anchors) return null;
  const { cys1, trp, cys2 } = anchors;
  // One stop may be a single changed base. With more, the reading frame
  // is lost, and what stands at the places is there by chance.
  if (protein.slice(cys1, cys2).split('*').length > 2) return null;
  let fr3 = cys2 - rules.fr3 + 1;
  // The residues early in FR3 say where it starts in an allele whose FR3
  // is longer or shorter than usual.
  const marked = (start) => rules.landmark.then.every((set, i) => set.includes(protein[start - 1 + rules.landmark.into + 1 + i] ?? ''));
  if (!marked(fr3)) {
    const shift = [1, -1, 2, -2, 3, -3].find((by) => marked(fr3 + by));
    if (shift) fr3 += shift;
  }
  const fr2End = trp + rules.fr2 - 1;
  const within = (length, [least, most]) => length >= least && length <= most;
  if (!within(trp - cys1 - 1, rules.cdr1) || !within(fr3 - fr2End - 1, rules.cdr2)) return null;
  const residues = [
    ['FR1', false, 1, cys1],
    ['CDR1', true, cys1 + 1, trp - 1],
    ['FR2', false, trp, fr2End],
    ['CDR2', true, fr2End + 1, fr3 - 1],
    ['FR3', false, fr3, cys2],
    ['CDR3', true, cys2 + 1, Infinity],
  ];
  return residues
    .map(([name, cdr, from, to]) => ({ name, cdr, from: 3 * (from - 1) + 1, to: Math.min(3 * to, sequence.length) }))
    .filter((region) => region.from <= region.to);
}

/**
 * The regions to mark an allele of the database with: `{ regions, by }`,
 * where `by` names the allele they were found in. That is the allele
 * itself, or, when it lacks one of the three residues, another allele of
 * its gene with as many bases (the first by name): alleles of a gene of
 * one length differ in single bases, so their regions lie at the same
 * places. `null` when neither gives regions, or none are known for the
 * kind of chain.
 */
export function regionsFor(name, database) {
  const chain = chainOf(name);
  const sequence = database?.get(name);
  if (!chain || !sequence) return null;
  const own = regionsOf(sequence, chain);
  if (own) return { regions: own, by: name };
  const gene = geneOf(name);
  const others = [...database.keys()]
    .filter((other) => other !== name && geneOf(other) === gene && database.get(other).length === sequence.length)
    .sort((a, b) => a.localeCompare(b, 'en', { numeric: true }));
  for (const other of others) {
    const regions = regionsOf(database.get(other), chain);
    if (regions) return { regions, by: other };
  }
  return null;
}

/** The region a base of the allele lies in (position from 1). */
export const regionAt = (regions, position) => (regions && position ? regions.find((region) => position >= region.from && position <= region.to) ?? null : null);

/** The codon a base belongs to, counted from the first base of the allele. */
export const codonAt = (position) => Math.ceil(position / 3);

/**
 * What a changed base does to the protein: `{ codon, from, to, bases }`
 * with the codon counted from the first base of the allele, the amino
 * acids before and after, and the codons. `null` where the codon is not
 * whole in the sequence.
 */
export function aminoAcidChange(sequence, position, newBase) {
  const codon = codonAt(position);
  const start = 3 * (codon - 1);
  if (position < 1 || start + 3 > sequence.length) return null;
  const before = sequence.slice(start, start + 3).toUpperCase();
  const after = (before.slice(0, position - 1 - start) + newBase + before.slice(position - start)).toUpperCase();
  const [from, to] = [aminoAcid(before), aminoAcid(after)];
  if (!from || !to) return null;
  return { codon, from, to, bases: [before, after] };
}
