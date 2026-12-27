// The rows of a table of sequences per donor (`search exact`, `discover
// alleles`, `discover dgenes`), one for what is to be counted.
//
// A table can have several rows for one sequence of one donor: a row for
// every version of the bases beside it (`--flank-variants` above 1), each
// with all reads of the sequence in `count`, and a row for every well the
// donor sits in, each with the reads of that well. Whoever counts
// sequences or donors by rows counts them more than once.

import { numberOf } from './tables.js';

/** The rows under one key, in the order in which the keys first come. */
function gathered(rows, keyOf) {
  const groups = new Map();
  for (const row of rows) {
    const key = JSON.stringify(keyOf(row));
    const group = groups.get(key);
    if (group) group.push(row);
    else groups.set(key, [row]);
  }
  return [...groups.values()];
}

/** The row of which `value` is highest; of several, the first. */
const highest = (rows, value) => rows.reduce((best, row) => (value(row) > value(best) ? row : best));

/**
 * One row for every sequence of a well: the version of the bases beside
 * it that most reads show stands for the sequence. `rows` are records
 * (tables.js) with `well`, `donor`, `allele_name` and, where the table
 * has it, `flank_index`, the rank of the version.
 */
export const onePerWell = (rows) => gathered(rows, (row) => [row.well, row.donor, row.allele_name])
  .map((versions) => highest(versions, (row) => -(numberOf(row.flank_index) ?? 1)));

/**
 * One row for every sequence of a donor: that of the well with most reads
 * of it, with the reads of all its wells in `count` and
 * `absorbed_reads`.
 */
export const onePerDonor = (rows) => gathered(onePerWell(rows), (row) => [row.donor, row.allele_name]).map((wells) => {
  const best = highest(wells, (row) => numberOf(row.count) ?? 0);
  if (wells.length === 1) return best;
  const sum = (column) => (best[column] === undefined ? undefined : String(wells.reduce((total, row) => total + (numberOf(row[column]) ?? 0), 0)));
  return { ...best, count: sum('count'), absorbed_reads: sum('absorbed_reads') };
});
