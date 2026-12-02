// Alleles that are carried together: the pairs `analyze cooccurrence`
// writes, joined into groups at a strength that can be chosen.
//
// A group is a set of alleles held together by pairs that occur in the
// same donors: a candidate for a stretch of chromosome inherited in one
// piece. Nothing here needs a page.

import { isNew } from './platemodel.js';
import { numberOf, records } from './tables.js';

/** Pairs with a q-value above this can easily arise by chance. */
export const CHANCE = 0.05;

/** The pairs of the table the command wrote. */
export function pairsOf(table) {
  return records(table, ['allele_a', 'allele_b', 'donors_a', 'donors_b', 'donors_both', 'donors_both_expected', 'phi', 'p_value', 'q_value'])
    .map((row) => ({
      a: row.allele_a,
      b: row.allele_b,
      donorsA: numberOf(row.donors_a),
      donorsB: numberOf(row.donors_b),
      both: numberOf(row.donors_both),
      expected: numberOf(row.expected),
      phi: numberOf(row.phi) ?? 0,
      p: numberOf(row.p_value),
      q: numberOf(row.q_value),
    }))
    .filter((pair) => pair.a && pair.b);
}

/**
 * Who carries what, from the table the command read:
 * `{ of: Map(allele -> Set(donor)), donors: Set, fresh: Set(allele) }`.
 * `fresh` are the alleles the table marks as not in the database.
 */
export function carriersOf(table, { donor = 'case', allele = 'allele_name' } = {}) {
  const of = new Map();
  const donors = new Set();
  const fresh = new Set();
  for (const row of records(table, [donor, allele, 'nearest_allele', 'db_distance'])) {
    const name = row[allele];
    if (!name || !row[donor]) continue;
    if (!of.has(name)) of.set(name, new Set());
    of.get(name).add(row[donor]);
    donors.add(row[donor]);
    if (isNew({ allele_name: name, nearest_allele: row.nearest_allele, db_distance: row.db_distance })) fresh.add(name);
  }
  return { of, donors, fresh };
}

const keyOf = (a, b) => (a < b ? `${a}\t${b}` : `${b}\t${a}`);

/** Whether a pair holds two alleles together at this strength. */
export const holds = (pair, { atLeast, notByChance }) => pair.phi >= atLeast && (!notByChance || (pair.q !== null && pair.q <= CHANCE));

/**
 * Join alleles into groups: two alleles are in one group when a chain of
 * pairs that hold leads from one to the other.
 *
 * Returns `[{ alleles, links, pairs, strength }]`: `links` are the pairs
 * that hold the group together, `pairs` every pair of its alleles the
 * table has, and `strength` the mean phi over all pairs of its alleles
 * (a pair without a shared donor counts as 0). Strongest group first.
 */
export function groupsOf(pairs, { atLeast, notByChance }) {
  const links = pairs.filter((pair) => holds(pair, { atLeast, notByChance }));
  const group = new Map();
  const find = (allele) => {
    let root = allele;
    while (group.get(root) !== root) root = group.get(root);
    group.set(allele, root);
    return root;
  };
  for (const { a, b } of links) {
    for (const allele of [a, b]) if (!group.has(allele)) group.set(allele, allele);
    group.set(find(a), find(b));
  }
  const members = new Map();
  for (const allele of group.keys()) {
    const root = find(allele);
    if (!members.has(root)) members.set(root, []);
    members.get(root).push(allele);
  }
  const known = new Map(pairs.map((pair) => [keyOf(pair.a, pair.b), pair]));
  return [...members.values()].map((alleles) => {
    const inside = [];
    let sum = 0;
    for (let i = 0; i < alleles.length; i += 1) {
      for (let j = i + 1; j < alleles.length; j += 1) {
        const pair = known.get(keyOf(alleles[i], alleles[j]));
        if (pair) inside.push(pair);
        sum += pair?.phi ?? 0;
      }
    }
    const of = new Set(alleles);
    return {
      alleles: alleles.sort((x, y) => x.localeCompare(y, 'en', { numeric: true })),
      links: links.filter((pair) => of.has(pair.a)),
      pairs: inside.sort((x, y) => y.phi - x.phi),
      strength: sum / ((alleles.length * (alleles.length - 1)) / 2),
    };
  }).sort((x, y) => y.strength - x.strength || y.alleles.length - x.alleles.length || x.alleles[0].localeCompare(y.alleles[0]));
}

/**
 * How the donors stand to a group: `{ all, some, rows }`. `rows` has one
 * entry per donor that carries any allele of the group, those with most
 * of them first: `{ donor, carried: Set(allele) }`.
 */
export function donorsOf(group, carriers) {
  const carried = new Map();
  for (const allele of group.alleles) {
    for (const donor of carriers.of.get(allele) ?? []) {
      if (!carried.has(donor)) carried.set(donor, new Set());
      carried.get(donor).add(allele);
    }
  }
  const rows = [...carried].map(([donor, alleles]) => ({ donor, carried: alleles }))
    .sort((x, y) => y.carried.size - x.carried.size || x.donor.localeCompare(y.donor, 'en', { numeric: true }));
  const all = rows.filter((row) => row.carried.size === group.alleles.length).length;
  return { all, some: rows.length - all, rows };
}
