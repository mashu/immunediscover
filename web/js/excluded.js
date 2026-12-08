// Donors and alleles left out of the result of a step.
//
// The page keeps only the names. The rows are sorted by the program
// (`table exclude`): the rows that are included go to one table, which
// the next steps read, and the rows of the excluded donors and alleles to
// another.
// The table the step wrote stays as it is, so bringing a donor or an
// allele back is running the command again without its name.

import { isNew } from './platemodel.js';
import { numberOf, records } from './tables.js';

/** Nothing excluded. */
export const nothing = () => ({ donors: [], alleles: [] });

export const isNothing = (choice) => !choice || (choice.donors.length === 0 && choice.alleles.length === 0);

/** How many donors and alleles are excluded. */
export const countOf = (choice) => (choice ? choice.donors.length + choice.alleles.length : 0);

/** The choice with `name` excluded (`out`) or brought back, among its `kind` ("donors" or "alleles"). */
export function withName(choice, kind, name, out) {
  const names = choice[kind].filter((other) => other !== name);
  if (out) names.push(name);
  return { ...choice, [kind]: names };
}

/** The choice with several names excluded (`out`) or brought back. */
export function withNames(choice, kind, names, out) {
  const these = new Set(names);
  const others = choice[kind].filter((other) => !these.has(other));
  return { ...choice, [kind]: out ? [...others, ...these] : others };
}

/**
 * The tables written for the result at `result` ("alleles.tsv.gz"): the
 * names as the command takes them, and the files it writes.
 */
export function tablesFor(result) {
  const base = result.replace(/\.gz$/, '').replace(/\.tsv$/, '');
  const included = `${base}.included.tsv`;
  const excluded = `${base}.excluded.tsv`;
  return { included, excluded, includedFile: `${included}.gz`, excludedFile: `${excluded}.gz` };
}

/** Every file the command leaves for the result at `result`: the two tables, their indices and the record of the run. */
export function filesFor(result) {
  const { included, includedFile, excludedFile } = tablesFor(result);
  return [includedFile, excludedFile, `${includedFile}.gzi`, `${excludedFile}.gzi`, `${included}.run.tsv`];
}

/** The command that sorts the rows of `result` by `choice`. */
export function commandFor(result, choice) {
  const { included, excluded } = tablesFor(result);
  return [
    'table', 'exclude', result, included, '--excluded', excluded,
    ...(choice.donors.length > 0 ? ['--donors', ...choice.donors] : []),
    ...(choice.alleles.length > 0 ? ['--alleles', ...choice.alleles] : []),
    '--no-log',
  ];
}

/**
 * What the command said: `{ rows, out, included, absent }`, the rows of
 * the table, how many were excluded and how many are included, and the
 * names that are not in the table. `null` when it did not say.
 */
export function saidBy(text) {
  const count = (digits) => Number(digits.replace(/,/g, ''));
  const total = text.match(/([\d,]+) of ([\d,]+) rows? excluded, ([\d,]+) kept/);
  if (!total) return null;
  const absent = [...text.matchAll(/^(?:.*? )?(Donor|Allele) (.+) is not in the table$/gm)].map((found) => ({ kind: found[1] === 'Donor' ? 'donors' : 'alleles', name: found[2] }));
  return { out: count(total[1]), rows: count(total[2]), included: count(total[3]), absent };
}

const byName = (a, b) => a.name.localeCompare(b.name, undefined, { numeric: true });

/**
 * The donors and alleles of a table of results, to choose from:
 * `{ donors: [{ name, well, rows }], alleles: [{ name, gene, donors, isNew }] }`.
 * A table without the column `case` has no donors to exclude, one without
 * `allele_name` no alleles.
 */
export function listOf(table) {
  const has = (column) => table.columns.includes(column);
  const donors = new Map();
  const alleles = new Map();
  for (const record of records(table, ['well', 'case', 'allele_name', 'gene', 'nearest_allele', 'db_distance'])) {
    if (has('case') && record.case) {
      const donor = donors.get(record.case) ?? { name: record.case, well: numberOf(record.well), rows: 0 };
      donor.rows += 1;
      donors.set(record.case, donor);
    }
    if (has('allele_name') && record.allele_name) {
      const allele = alleles.get(record.allele_name) ?? { name: record.allele_name, gene: record.gene ?? record.allele_name.split('*')[0], carriers: new Set(), rows: 0, isNew: isNew(record) };
      allele.rows += 1;
      if (record.case) allele.carriers.add(record.case);
      alleles.set(record.allele_name, allele);
    }
  }
  return {
    donors: [...donors.values()].sort((a, b) => (a.well ?? Infinity) - (b.well ?? Infinity) || byName(a, b)),
    alleles: [...alleles.values()].map(({ carriers, ...allele }) => ({ ...allele, donors: carriers.size })).sort(byName),
  };
}

/** The donors of the plate, for a table too large to read: `[{ name, well, rows }]` with the reads of each as its rows. */
export function donorsOfPlate(model) {
  return [...model.wells.values()]
    .filter((well) => well.donor && (well.reads ?? 0) > 0)
    .map((well) => ({ name: well.donor, well: well.well, rows: well.reads }))
    .sort((a, b) => a.well - b.well);
}

/**
 * The steps whose result no longer rests on what the steps before them
 * pass on. `steps` are the steps in their order, each `{ id, done, read,
 * reads }`: `read` is what it read when it ran and `reads` what it would
 * read now, both by the input (`{ input: 'path#added' }`), and `from` the
 * steps its inputs are taken from. A step is behind when it would read
 * another file than it did, or reads from a step that is behind.
 */
export function behind(steps) {
  const late = new Set();
  for (const step of steps) {
    if (!step.done) continue;
    const changed = Object.entries(step.reads).some(([input, now]) => step.read?.[input] !== undefined && step.read[input] !== now);
    if (changed || step.from.some((id) => late.has(id))) late.add(step.id);
  }
  return [...late];
}
