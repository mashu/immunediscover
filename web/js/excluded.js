// Donors and alleles left out of the result of a step.
//
// The page keeps only the names. The rows are sorted by the program
// (`table exclude`): the rows that are included go to one table, which
// the next steps read, and the rows of the excluded donors and alleles to
// another.
// The table the step wrote stays as it is, so bringing a donor or an
// allele back is running the command again without its name.

import { isNew, wellOf } from './platemodel.js';
import { optionWords } from './spec.js';
import { records } from './tables.js';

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

/**
 * The command that sorts the rows of `result` by `choice`. A name of a
 * table that begins with a minus comes after `--`, as in `commandLine`.
 */
export function commandFor(result, choice) {
  const { included, excluded } = tablesFor(result);
  const options = [
    ...optionWords('excluded', [excluded]),
    ...(choice.donors.length > 0 ? optionWords('donors', choice.donors) : []),
    ...(choice.alleles.length > 0 ? optionWords('alleles', choice.alleles) : []),
    '--no-log',
  ];
  return result.startsWith('-') ? ['table', 'exclude', ...options, '--', result, included] : ['table', 'exclude', result, included, ...options];
}

/**
 * What is said where a step finds nothing to read because the step
 * called `name` passes nothing on: its rows could not be sorted by what
 * is excluded there, because of `error`, or, without one, are still to
 * be sorted.
 */
export const heldBackSaid = (name, error) => (error
  ? `“${name}” passes nothing on: its rows could not be sorted by what is excluded there (${error.replace(/\.$/, '')}). Its tab “Excluded” has a button that tries again.`
  : `The rows of “${name}” are still being sorted by what is excluded there.`);

const byName = (a, b) => a.name.localeCompare(b.name, undefined, { numeric: true });

/**
 * The donors and alleles of a table of results, to choose from:
 * `{ donors: [{ name, wells, rows }], alleles: [{ name, gene, donors, isNew }] }`.
 * `wells` are the numbers of the wells the rows of a donor name: none in
 * a table without wells, several for a donor that sits in several. A
 * table without the column `donor` has no donors to exclude, one without
 * `allele_name` no alleles.
 */
export function listOf(table) {
  const has = (column) => table.columns.includes(column);
  const donors = new Map();
  const alleles = new Map();
  for (const record of records(table, ['well', 'donor', 'allele_name', 'gene', 'nearest_allele', 'db_distance'])) {
    if (has('donor') && record.donor) {
      const donor = donors.get(record.donor) ?? { name: record.donor, wells: [], rows: 0 };
      const well = wellOf(record.well);
      if (well !== null && !donor.wells.includes(well)) donor.wells.push(well);
      donor.rows += 1;
      donors.set(record.donor, donor);
    }
    if (has('allele_name') && record.allele_name) {
      const allele = alleles.get(record.allele_name) ?? { name: record.allele_name, gene: record.gene ?? record.allele_name.split('*')[0], carriers: new Set(), rows: 0, isNew: isNew(record) };
      allele.rows += 1;
      if (record.donor) allele.carriers.add(record.donor);
      alleles.set(record.allele_name, allele);
    }
  }
  for (const donor of donors.values()) donor.wells.sort((a, b) => a - b);
  return {
    donors: [...donors.values()].sort((a, b) => (a.wells[0] ?? Infinity) - (b.wells[0] ?? Infinity) || byName(a, b)),
    alleles: [...alleles.values()].map(({ carriers, ...allele }) => ({ ...allele, donors: carriers.size })).sort(byName),
  };
}

/**
 * The donors of the plate, for a table too large to read:
 * `[{ name, wells, rows }]`, with the reads of a donor as its rows. A
 * donor that sits in several wells is one donor, with the reads of all
 * of them.
 */
export function donorsOfPlate(model) {
  const donors = new Map();
  for (const well of model.wells.values()) {
    if (!well.donor || !((well.reads ?? 0) > 0)) continue;
    const donor = donors.get(well.donor) ?? { name: well.donor, wells: [], rows: 0 };
    donor.wells.push(well.well);
    donor.rows += well.reads;
    donors.set(well.donor, donor);
  }
  for (const donor of donors.values()) donor.wells.sort((a, b) => a - b);
  return [...donors.values()].sort((a, b) => a.wells[0] - b.wells[0]);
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
