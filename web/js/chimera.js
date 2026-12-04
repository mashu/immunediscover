// Chimeras: sequences that start like one sequence of a donor and end
// like another.
//
// `analyze chimera` judges every sequence of a table and writes its
// answer into the columns chimera, chimera_reason, chimera_in_donor,
// chimera_start, chimera_end, chimera_overlap, chimera_overlap_first,
// chimera_overlap_last, chimera_start_differences,
// chimera_end_differences, chimera_donors, chimera_other_donors,
// chimera_parent_ratio and chimera_probability. Here those columns are
// read.

import { differencesOf } from './align.js';

/** A number of a table cell, or null. */
const numberOf = (text) => (text === undefined || text === null || text === '' || Number.isNaN(Number(text)) ? null : Number(text));

/**
 * The sequences of a table that `analyze chimera` judged, one entry per
 * different sequence: `{ name, sequence, isNew, answer, reason, start,
 * end, overlap, overlapFirst, overlapLast, startDifferences,
 * endDifferences, donors, otherDonors, ratio, probability, rows }`.
 * `start` and `end` name the two sequences it could be joined from (null
 * when it is never a join); the four after `overlap` say where the join
 * lies and where the sequence differs from the two (`joinOf`, `between`); `probability` is how likely its bases are those of a
 * chimera; `rows` are its rows, `{ donor, well, reads, here }`, with
 * `here` the answer in that donor. `isNew(record)` tells whether a row is
 * of a sequence that is not in the database.
 */
export function judgedOf(records, isNew = () => false) {
  const sequences = new Map();
  for (const record of records) {
    let entry = sequences.get(record.sequence);
    if (!entry) {
      entry = {
        name: record.allele_name,
        sequence: record.sequence,
        isNew: isNew(record),
        answer: record.chimera || 'no',
        reason: record.chimera_reason ?? '',
        start: record.chimera_start || null,
        end: record.chimera_end || null,
        overlap: numberOf(record.chimera_overlap),
        overlapFirst: record.chimera_overlap_first === undefined ? undefined : numberOf(record.chimera_overlap_first),
        overlapLast: record.chimera_overlap_last === undefined ? undefined : numberOf(record.chimera_overlap_last),
        startDifferences: record.chimera_start_differences,
        endDifferences: record.chimera_end_differences,
        donors: numberOf(record.chimera_donors) ?? 0,
        otherDonors: numberOf(record.chimera_other_donors) ?? 0,
        ratio: numberOf(record.chimera_parent_ratio),
        probability: numberOf(record.chimera_probability),
        rows: [],
      };
      sequences.set(record.sequence, entry);
    }
    entry.rows.push({ donor: record.case, well: numberOf(record.well), reads: numberOf(record.count) ?? 0, here: record.chimera_in_donor || 'no' });
  }
  return [...sequences.values()];
}

/**
 * The error rate of the plate, when the step was asked to measure it
 * (column chimera_error_rate): `{ asked, rate }`, with `rate` null when
 * it could not be measured. `table` is `{ columns, rows }`.
 */
export function errorRateOf(table) {
  const at = table.columns.indexOf('chimera_error_rate');
  if (at < 0) return { asked: false, rate: null };
  return { asked: true, rate: table.rows.length > 0 ? numberOf(table.rows[0][at]) : null };
}

/**
 * Where a sequence changes from the one it starts like to the one it
 * ends like, as the columns chimera_overlap_first and
 * chimera_overlap_last say: `{ length, lastOfStart, firstOfEnd, overlap }`,
 * or null when the table does not say. Bases 1 to `lastOfStart` are those
 * of the start sequence alone, bases from `firstOfEnd` on those of the end
 * sequence alone (counted from 1); the `overlap` bases between fit both,
 * and the change lies somewhere among them.
 */
export function joinOf(entry) {
  if (!entry.sequence || entry.overlapFirst === null || entry.overlapLast === null) return null;
  if (entry.overlapFirst === undefined || entry.overlapLast === undefined) return null;
  return {
    length: entry.sequence.length,
    lastOfStart: entry.overlapFirst - 1,
    firstOfEnd: entry.overlapLast + 1,
    overlap: Math.max(0, entry.overlapLast - entry.overlapFirst + 1),
  };
}

/**
 * A sequence between the two it could be joined from, base by base, as
 * the columns chimera_start_differences and chimera_end_differences say.
 * Returns null unless the three are of one length (no base is missing or
 * added in either column). Otherwise `telling` lists the places where the
 * two differ from each other, `[{ position, start, end, here, like }]`
 * with `like` one of `'start'`, `'end'`, `'neither'`: only there can a
 * base be told to come from one of them. `fromStart` and `fromEnd` are
 * the places where the sequence differs from the one and from the other
 * (positions counted from 1).
 */
export function between(entry) {
  const [ofStart, ofEnd] = [differencesOf(entry.startDifferences), differencesOf(entry.endDifferences)];
  if (!entry.sequence || entry.startDifferences === undefined || entry.endDifferences === undefined) return null;
  if (!ofStart || !ofEnd || [...ofStart, ...ofEnd].some((difference) => difference.kind !== 'substitution')) return null;
  const sequence = entry.sequence.toUpperCase();
  const [inStart, inEnd] = [ofStart, ofEnd].map((list) => new Map(list.map((difference) => [difference.position, difference.from])));
  const telling = [];
  for (const position of [...new Set([...inStart.keys(), ...inEnd.keys()])].sort((a, b) => a - b)) {
    const here = sequence[position - 1];
    const [start, end] = [inStart.get(position) ?? here, inEnd.get(position) ?? here];
    if (start !== end) telling.push({ position, start, end, here, like: here === start ? 'start' : here === end ? 'end' : 'neither' });
  }
  return { length: sequence.length, telling, fromStart: [...inStart.keys()], fromEnd: [...inEnd.keys()] };
}
