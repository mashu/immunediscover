// Alleles that are carried together: the pairs `analyze cooccurrence`
// writes, and the groups it put the alleles in.
//
// A group is a set of alleles held together by pairs that occur in the
// same donors: a candidate for a stretch of chromosome inherited in one
// piece. Nothing here needs a page.

import { isNew } from './platemodel.js';
import { numberOf, records } from './tables.js';

/** The pairs of the table the command wrote. */
export function pairsOf(table) {
  return records(table, ['allele_a', 'allele_b', 'donors_a', 'donors_b', 'donors_both', 'donors_both_expected', 'phi', 'p_value', 'q_value', 'group_id', 'joins_group', 'group_phi_mean'])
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
      group: row.group_id === undefined ? undefined : numberOf(row.group_id),
      joins: row.joins_group === 'true',
      groupStrength: numberOf(row.group_phi_mean),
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

/** Whether a pair holds two alleles together at this strength. */
/**
 * The groups the command put the alleles in, read from its table of
 * pairs (columns `group_id`, `joins_group`, `group_phi_mean`).
 *
 * Returns `[{ alleles, links, pairs, strength }]`: `links` are the pairs
 * that hold the group together, `pairs` every pair of its alleles the
 * table has, and `strength` the mean phi over all pairs of its alleles.
 * Strongest group first.
 */
export function groupsOf(pairs) {
  const groups = new Map();
  for (const pair of pairs) {
    if (pair.group === null || pair.group === undefined) continue;
    if (!groups.has(pair.group)) groups.set(pair.group, { alleles: new Set(), links: [], pairs: [], strength: pair.groupStrength ?? 0 });
    const group = groups.get(pair.group);
    group.alleles.add(pair.a).add(pair.b);
    group.pairs.push(pair);
    if (pair.joins) group.links.push(pair);
  }
  return [...groups.values()].map((group) => ({
    alleles: [...group.alleles].sort((x, y) => x.localeCompare(y, 'en', { numeric: true })),
    links: group.links,
    pairs: group.pairs.sort((x, y) => y.phi - x.phi),
    strength: group.strength,
  })).sort((x, y) => y.strength - x.strength || y.alleles.length - x.alleles.length || x.alleles[0].localeCompare(y.alleles[0]));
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
