// The index sheet of a plate, read as the program reads it
// (src/io/index_sheet.rs): which line is which well, and what a row may
// hold. Page and program are held to one rule by the cases in
// tests/data/wells/: each is a sheet with the wells it must give, or the
// cause for which it is refused, and both readers are tested against
// all of them.
//
// The sheet is a table, read by the rules of every table (`tableOf` in
// tables.js): the first line names the columns, every line a row with a
// cell for every column, nothing passed over and nothing guessed. Its
// cells are separated by tabs, or by commas when its first line holds no
// tab; in a comma-separated sheet a cell may stand in double quotes, in a
// tab-separated one a quotation mark is a character of its cell.
//
// A well is the place of its row: the first row under the first line is
// well 1. A blank line is a well that is not used, like a row whose two
// indices are left empty; blank lines after the last row are no wells.
//
// Whether two rows can be told apart is for the program to say when it
// splits the reads. The page reads the sheet for the places of its rows.

import { TableRefused, bytesOf, renamedNote, sizeOf, tableOf } from './tables.js';

/** The columns of the index sheet, in the order the program asks for. */
export const SHEET_COLUMNS = ['forward_index', 'reverse_index', 'donor'];

/** The bases an index is written in, and the codes for several of them. */
const INDEX_LETTERS = 'ACGTRYSWKMBDHVN';

/** No sheet of indices is this large: a larger file was chosen by mistake. */
export const LARGEST_SHEET = 8 * 1024 * 1024;

/** A sheet the program does not take. Its message says why, as the end of a sentence. */
export class SheetRefused extends Error {}

/** The first character of an index that is no base, or `undefined`. */
function notABase(index) {
  return [...index].find((letter) => !/^[A-Za-z]$/.test(letter) || !INDEX_LETTERS.includes(letter.toUpperCase()));
}

/**
 * The bases a letter of an index stands for, as a set: A is 1, C is 2,
 * G is 4, T is 8, and a code for several bases is their sum
 * (`bases_of` in `src/io/index_sheet.rs`).
 */
const BASES = { A: 1, C: 2, G: 4, T: 8, R: 5, Y: 10, S: 6, W: 9, K: 12, M: 3, B: 14, D: 13, H: 11, V: 7, N: 15 };

/**
 * Whether a read can carry both indices at one end: laid on each other
 * from the start of the read (`fromStart`) or from its end, they share
 * a base that both allow at every place.
 */
function canStandTogether(a, b, fromStart) {
  const shared = Math.min(a.length, b.length);
  const [x, y] = fromStart ? [a.slice(0, shared), b.slice(0, shared)] : [a.slice(a.length - shared), b.slice(b.length - shared)];
  return [...x].every((letter, at) => (BASES[letter] & BASES[y[at]]) !== 0);
}

/** The first two rows (counted from 0) that one read could be given to, or null. */
function rowsNotToldApart(rows) {
  const used = rows.map((row, at) => [row, at]).filter(([row]) => isUsed(row));
  for (let i = 0; i < used.length; i += 1) {
    for (let j = i + 1; j < used.length; j += 1) {
      const [[a, first], [b, second]] = [used[i], used[j]];
      if (canStandTogether(a.forward, b.forward, true) && canStandTogether(a.reverse, b.reverse, false)) return [first, second];
    }
  }
  return null;
}

/** A name of blanks only, or none: Unicode's white space, as the program trims it. */
const BLANK = /^\p{White_Space}*$/u;

/** The first two rows (counted from 0) whose donors are two only by blanks before or after the name, or null. */
function donorsToldApartByBlanks(rows) {
  const firstOf = new Map();
  for (const [at, row] of rows.entries()) {
    if (!isUsed(row)) continue;
    const name = row.donor.replace(/^\p{White_Space}+|\p{White_Space}+$/gu, '');
    const first = firstOf.get(name) ?? at;
    firstOf.set(name, first);
    if (rows[first].donor !== row.donor) return [first, at];
  }
  return null;
}

/**
 * The rows of an index sheet, the first being well 1:
 * `[{ forward, reverse, donor }]`, with the indices in upper case. A row
 * without indices (both `''`) is a well that is not used. `text` is the
 * sheet as it stands in the file.
 *
 * Throws `SheetRefused` for a sheet the program does not take: one that
 * breaks the rules of a table, other columns than the three, an index
 * that holds something that is no base, one index without the other,
 * indices without a donor (or with a donor of blanks), two donors that
 * differ only in blanks before or after the name, and two rows that one
 * read could be given to.
 */
export function sheetRows(text) {
  return rowsOfSheet(new TextEncoder().encode(text));
}

/** The rows of the index sheet in its bytes (`sheetRows`). */
function rowsOfSheet(bytes) {
  let table;
  try {
    table = tableOf(bytes, { sheet: true });
  } catch (error) {
    throw error instanceof TableRefused ? new SheetRefused(error.message) : error;
  }
  if (table.columns.length !== SHEET_COLUMNS.length || table.columns.some((name, i) => name !== SHEET_COLUMNS[i])) {
    const renamed = renamedNote(table.columns);
    throw new SheetRefused(`its first line must name exactly the columns ${SHEET_COLUMNS.join(', ')}, in this order, separated by tabs or by commas; it names: ${table.columns.join(', ')}${renamed ? `. ${renamed}` : ''}`);
  }
  const rows = table.rows.map(([forwardCell, reverseCell, donor], at) => {
    const row = at + 1;
    const index = (which, written) => {
      const other = notABase(written);
      if (other !== undefined) throw new SheetRefused(`row ${row} has the ${which} index '${written}', and '${other}' is no base`);
      return written.toUpperCase();
    };
    const [forward, reverse] = [index('forward', forwardCell), index('reverse', reverseCell)];
    if ((forward === '') !== (reverse === '')) {
      const [has, lacks] = forward === '' ? ['reverse', 'forward'] : ['forward', 'reverse'];
      throw new SheetRefused(`row ${row} has a ${has} index but no ${lacks} index`);
    }
    if (forward !== '' && BLANK.test(donor)) throw new SheetRefused(`row ${row} has indices but no donor`);
    return { forward, reverse, donor };
  });
  // Blank lines at the end of the file are no wells.
  const blank = (row) => row.forward === '' && row.reverse === '' && row.donor === '';
  while (rows.length > 0 && blank(rows.at(-1))) rows.pop();
  const alike = donorsToldApartByBlanks(rows);
  if (alike) {
    const [a, b] = alike.map((at) => rows[at].donor);
    throw new SheetRefused(`rows ${alike[0] + 1} and ${alike[1] + 1} have the donors '${a}' and '${b}', which differ only in blanks before or after the name`);
  }
  const clash = rowsNotToldApart(rows);
  if (clash) {
    const [a, b] = clash.map((at) => rows[at]);
    const how = a.forward === b.forward && a.reverse === b.reverse ? 'have the same pair of indices'
      : 'cannot be told apart: a read that carries the two indices of the one also carries those of the other';
    throw new SheetRefused(`rows ${clash[0] + 1} and ${clash[1] + 1} ${how}. A read is given to one well only, so every well needs a pair of indices of its own`);
  }
  return rows;
}

/** Whether a row of the sheet is a well that takes reads: it has its two indices. */
export const isUsed = (row) => row.forward !== '' && row.reverse !== '';

/** The rows of the index sheet in a file (`sheetRows`), unpacked when it is gzip. */
export async function readSheet(blob) {
  const bytes = await bytesOf(blob, LARGEST_SHEET);
  if (bytes === null) throw new SheetRefused(`it holds more than ${sizeOf(LARGEST_SHEET)}, which no sheet of indices does`);
  return rowsOfSheet(bytes);
}
