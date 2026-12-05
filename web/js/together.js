// Alleles that are carried together: the pairs `analyze cooccurrence`
// writes, and the groups it put the alleles in.
//
// A group is a set of alleles of which every two occur in the same
// donors, one allele of a gene: a candidate for a stretch of chromosome
// inherited in one piece. Nothing here needs a page.

import { isNew } from './platemodel.js';
import { numberOf, records } from './tables.js';

/**
 * The pairs of the table the command wrote. `together`: the pair is as
 * strong as the step asked for. `sameGene`: two alleles of one gene.
 */
export function pairsOf(table) {
  return records(table, ['allele_a', 'allele_b', 'donors_a', 'donors_b', 'donors_both', 'donors_both_expected', 'phi', 'p_value', 'q_value', 'goes_together', 'same_gene', 'group_id', 'group_phi_mean', 'group_donors_all', 'group_donors_any'])
    .map((row) => ({
      a: row.allele_a,
      b: row.allele_b,
      donorsA: numberOf(row.donors_a),
      donorsB: numberOf(row.donors_b),
      both: numberOf(row.donors_both),
      expected: numberOf(row.donors_both_expected),
      phi: numberOf(row.phi) ?? 0,
      p: numberOf(row.p_value),
      q: numberOf(row.q_value),
      together: row.goes_together === 'true',
      sameGene: row.same_gene === 'true',
      group: row.group_id === undefined ? undefined : numberOf(row.group_id),
      groupStrength: numberOf(row.group_phi_mean),
      groupAll: numberOf(row.group_donors_all),
      groupAny: numberOf(row.group_donors_any),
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

/**
 * The groups the command put the alleles in, read from its table of
 * pairs. In a group every two alleles go together, and it has one allele
 * of a gene.
 *
 * Returns `[{ alleles, pairs, strength, donorsAll, donorsAny }]`:
 * `pairs` are the pairs of its alleles, strongest first, `strength` the
 * mean phi over them, `donorsAll` the donors that carry all its alleles
 * and `donorsAny` those that carry any. Strongest group first.
 */
export function groupsOf(pairs) {
  const groups = new Map();
  for (const pair of pairs) {
    if (pair.group === null || pair.group === undefined) continue;
    if (!groups.has(pair.group)) groups.set(pair.group, { alleles: new Set(), pairs: [], strength: pair.groupStrength ?? 0, donorsAll: pair.groupAll, donorsAny: pair.groupAny });
    const group = groups.get(pair.group);
    group.alleles.add(pair.a).add(pair.b);
    group.pairs.push(pair);
  }
  return [...groups.values()].map((group) => ({
    ...group,
    alleles: [...group.alleles].sort((x, y) => x.localeCompare(y, 'en', { numeric: true })),
    pairs: group.pairs.sort((x, y) => y.phi - x.phi),
  })).sort((x, y) => y.strength - x.strength || y.alleles.length - x.alleles.length || x.alleles[0].localeCompare(y.alleles[0]));
}

/**
 * The pairs of two alleles of one gene that go together, strongest
 * first. They are in no group together: a chromosome has one allele of a
 * gene.
 */
export function sameGeneTogether(pairs) {
  return pairs.filter((pair) => pair.sameGene && pair.together).sort((x, y) => y.phi - x.phi || x.a.localeCompare(y.a, 'en', { numeric: true }));
}

/**
 * The donors of a group, to draw them: `{ all, some, rows }`. `rows` has
 * one entry per donor that carries any allele of the group, those with
 * most of them first: `{ donor, carried: Set(allele) }`.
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
