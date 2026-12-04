#!/usr/bin/env node
// Where the residues that the regions are counted from stand in the V
// alleles of a FASTA file: the first cysteine, the tryptophan after it
// and the second cysteine (src/seq/regions.rs).
//
//     node scripts/region-anchors.mjs IGKV.fasta
//
// For V genes of a kind of chain the program has no regions for yet. The
// script prints counts only, no sequences: at which residue the first
// cysteine stands, how far behind it a tryptophan follows and what comes
// after that tryptophan, how far behind the tryptophan the second
// cysteine follows, and how many residues the allele has after it. From
// these the numbers for the chain are read (the rules of a chain in
// src/seq/regions.rs). Once a chain has its rules, `immunediscover fasta
// regions` says in how many alleles the regions are found.

import { readFileSync } from 'node:fs';

// The standard code, with the bases of a codon in the order T, C, A, G.
const CODE = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG';
const translate = (sequence) => {
  let protein = '';
  for (let at = 0; at + 3 <= sequence.length; at += 3) {
    const places = [...sequence.slice(at, at + 3)].map((base) => 'TCAG'.indexOf(base));
    protein += places.includes(-1) ? 'X' : CODE[places[0] * 16 + places[1] * 4 + places[2]];
  }
  return protein;
};

const [path] = process.argv.slice(2);
if (!path) {
  console.error('usage: node scripts/region-anchors.mjs V-ALLELES.fasta');
  process.exit(2);
}

const alleles = new Map();
let name = null;
for (const line of readFileSync(path, 'utf8').split('\n')) {
  const text = line.trim();
  if (text.startsWith('>')) {
    name = text.slice(1).split(/\s+/)[0];
    alleles.set(name, '');
  } else if (name && text) alleles.set(name, alleles.get(name) + text.toUpperCase().replace(/[^ACGT]/g, ''));
}

const counts = () => new Map();
const count = (map, key) => map.set(key, (map.get(key) ?? 0) + 1);
const shown = (map, most = 12) => [...map].sort((a, b) => b[1] - a[1]).slice(0, most).map(([key, n]) => `${key}: ${n}`).join(', ') || 'none';

const [firstCys, trp, secondCys, tail] = [counts(), counts(), counts(), counts()];
let stops = 0;
for (const sequence of alleles.values()) {
  const protein = translate(sequence);
  if (protein.includes('*')) stops += 1;
  // The first cysteine: the first one between residues 15 and 30.
  const cys1 = [...protein].findIndex((residue, i) => residue === 'C' && i + 1 >= 15 && i + 1 <= 30) + 1;
  count(firstCys, cys1 || 'none');
  if (!cys1) continue;
  // Every tryptophan in the 8 to 24 residues behind it, with what follows.
  const found = [];
  for (let place = cys1 + 8; place <= Math.min(cys1 + 24, protein.length); place++) {
    if (protein[place - 1] === 'W') found.push(place);
  }
  for (const place of found) count(trp, `+${place - cys1} W${protein.slice(place, place + 3)}`);
  if (found.length === 0) count(trp, 'none');
  const w = found[found.length - 1];
  if (!w) continue;
  // The last cysteine behind that tryptophan, with the two residues before it.
  const cys2 = protein.lastIndexOf('C') + 1;
  if (cys2 <= w + 30) {
    count(secondCys, 'none');
    continue;
  }
  count(secondCys, `+${cys2 - w} ${protein.slice(cys2 - 3, cys2)}`);
  count(tail, protein.length - cys2);
}

console.log(`${alleles.size} alleles; ${stops} with a stop when read from the first base`);
console.log(`first cysteine at residue    ${shown(firstCys)}`);
console.log(`tryptophan behind it         ${shown(trp, 20)}`);
console.log(`second cysteine behind the last such tryptophan\n                             ${shown(secondCys, 20)}`);
console.log(`residues after it            ${shown(tail)}`);
