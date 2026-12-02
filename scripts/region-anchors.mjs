#!/usr/bin/env node
// Where the residues that the regions are counted from stand in the V
// alleles of a FASTA file: the first cysteine, the tryptophan after it
// and the second cysteine (web/js/regions.js).
//
//     node scripts/region-anchors.mjs IGKV.fasta
//
// For V genes of a kind of chain the page has no regions for yet. The
// script prints counts only, no sequences: at which residue the first
// cysteine stands, how far behind it a tryptophan follows and what comes
// after that tryptophan, how far behind the tryptophan the second
// cysteine follows, and how many residues the allele has after it. From
// these the numbers for the chain are read (`CHAINS` in regions.js).
// With a chain the page knows (`--chain IGH`) it also says in how many
// alleles the regions are found and how long CDR1 and CDR2 are.

import { readFileSync } from 'node:fs';
import { CHAINS, regionsOf, translate } from '../web/js/regions.js';

const [path, ...rest] = process.argv.slice(2);
const chain = rest[0] === '--chain' ? rest[1] : null;
if (!path || (chain && !CHAINS[chain])) {
  console.error(`usage: node scripts/region-anchors.mjs V-ALLELES.fasta [--chain ${Object.keys(CHAINS).join('|')}]`);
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

if (chain) {
  const [cdr1, cdr2] = [counts(), counts()];
  let placed = 0;
  for (const sequence of alleles.values()) {
    const regions = regionsOf(sequence, chain);
    if (!regions) continue;
    placed += 1;
    count(cdr1, (regions[1].to - regions[1].from + 1) / 3);
    count(cdr2, (regions[3].to - regions[3].from + 1) / 3);
  }
  console.log(`\nwith the numbers of ${chain}: regions in ${placed} of ${alleles.size} alleles`);
  console.log(`residues of CDR1             ${shown(cdr1)}`);
  console.log(`residues of CDR2             ${shown(cdr2)}`);
}
