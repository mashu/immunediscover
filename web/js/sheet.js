// The index sheet of a plate, read as the program reads it
// (src/io/index_sheet.rs): which line is which well, and what a row may
// hold. Page and program are held to one rule by the cases in
// tests/data/wells/: each is a sheet with the wells it must give, and
// both readers are tested against all of them.
//
// A well is the place of its row: the first row under the header is
// well 1, and no line is passed over. A blank line is a well that is not
// used, like a row whose two indices are left empty; blank lines after
// the last row are no wells.
//
// Whether two rows can be told apart is for the program to say when it
// splits the reads. The page reads the sheet for the places of its rows.

import { bytesOf, sizeOf } from './tables.js';

/** The columns of the index sheet, in the order the program asks for. */
export const SHEET_COLUMNS = ['forward_index', 'reverse_index', 'case'];

/** The bases an index is written in, and the codes for several of them. */
const INDEX_LETTERS = 'ACGTRYSWKMBDHVN';

/** No sheet of indices is this large: a larger file was chosen by mistake. */
export const LARGEST_SHEET = 8 * 1024 * 1024;

/** A sheet the program does not take. Its message says why, as the end of a sentence. */
export class SheetRefused extends Error {}

/** Where the cell that begins at `from` ends: at the next delimiter or line break. */
function stopAfter(text, from, delimiter) {
  for (let at = from; at < text.length; at += 1) {
    if (text[at] === delimiter || text[at] === '\n') return at;
  }
  return text.length;
}

/**
 * The line that begins at `at`, as its cells: `{ cells, next }`, where
 * `next` is the start of the line after it. A cell in quotation marks is
 * the text between them (`""` stands for one mark, and the cell may hold
 * the delimiter and line breaks); a cell that is empty and not quoted is
 * `null`. A blank line is one such cell.
 */
function lineAt(text, at, delimiter) {
  const cells = [];
  let from = at;
  for (;;) {
    let cell;
    let stop;
    if (text[from] === '"') {
      cell = '';
      let inside = from + 1;
      for (;;) {
        const mark = text.indexOf('"', inside);
        if (mark < 0) throw new SheetRefused('a cell begins with a quotation mark and is never closed');
        cell += text.slice(inside, mark);
        inside = mark + 1;
        if (text[inside] !== '"') break;
        cell += '"';
        inside += 1;
      }
      // What stands between the closing mark and the end of the cell is no part of it.
      stop = stopAfter(text, inside, delimiter);
    } else {
      stop = stopAfter(text, from, delimiter);
      let written = text.slice(from, stop);
      // A line may end with a carriage return before its line feed.
      if (text[stop] !== delimiter && written.endsWith('\r')) written = written.slice(0, -1);
      cell = written === '' ? null : written;
    }
    cells.push(cell);
    const more = text[stop] === delimiter;
    from = Math.min(stop + 1, text.length);
    if (!more) return { cells, next: from };
  }
}

/** The first character of an index that is no base, or `undefined`. */
function notABase(index) {
  return [...index].find((letter) => !/^[A-Za-z]$/.test(letter) || !INDEX_LETTERS.includes(letter.toUpperCase()));
}

const shown = (cell) => (cell === null || cell === '' ? '(empty)' : cell);

/**
 * The rows of an index sheet, the first being well 1:
 * `[{ forward, reverse, donor }]`, with the indices in upper case. A row
 * without indices (both `''`) is a well that is not used. `text` is the
 * sheet as it stands in the file.
 *
 * Throws `SheetRefused` for a sheet the program does not take: other
 * columns than the three, a row with more cells, an index that holds
 * something that is no base, one index without the other, indices
 * without a donor.
 */
export function sheetRows(text) {
  // A byte order mark at the start is no part of the first name.
  let at = text.charCodeAt(0) === 0xfeff ? 1 : 0;
  // Blank lines before the header are no rows.
  for (;;) {
    if (text[at] === '\n') at += 1;
    else if (text[at] === '\r' && text[at + 1] === '\n') at += 2;
    else break;
  }
  // Tabs, or commas as a spreadsheet writes them: what the header line holds more of.
  const end = text.indexOf('\n', at);
  const first = text.slice(at, end < 0 ? text.length : end);
  const tabs = first.split('\t').length - 1;
  const delimiter = tabs > 0 && tabs >= first.split(',').length - 1 ? '\t' : ',';

  const header = lineAt(text, at, delimiter);
  if (header.cells.length !== SHEET_COLUMNS.length || header.cells.some((cell, i) => cell !== SHEET_COLUMNS[i])) {
    throw new SheetRefused(`its first line must name exactly the columns ${SHEET_COLUMNS.join(', ')}, in this order, separated by tabs or by commas; it names: ${header.cells.map(shown).join(', ')}`);
  }
  const rows = [];
  at = header.next;
  while (at < text.length) {
    const line = lineAt(text, at, delimiter);
    at = line.next;
    // A line that repeats the header is the start of a second sheet written behind the first, and no row.
    if (line.cells.length === header.cells.length && line.cells.every((cell, i) => cell === header.cells[i])) continue;
    const row = rows.length + 1;
    if (line.cells.length > SHEET_COLUMNS.length) {
      throw new SheetRefused(`row ${row} has ${line.cells.length} cells, and a row has three: the two indices and the donor`);
    }
    const [forward, reverse, donor] = SHEET_COLUMNS.map((_, i) => line.cells[i] ?? '');
    for (const [which, index] of [['forward', forward], ['reverse', reverse]]) {
      const other = notABase(index);
      if (other !== undefined) throw new SheetRefused(`row ${row} has the ${which} index '${index}', and '${other}' is no base`);
    }
    if ((forward === '') !== (reverse === '')) {
      const [has, lacks] = forward === '' ? ['reverse', 'forward'] : ['forward', 'reverse'];
      throw new SheetRefused(`row ${row} has a ${has} index but no ${lacks} index`);
    }
    if (forward !== '' && donor === '') throw new SheetRefused(`row ${row} has indices but no donor`);
    rows.push({ forward: forward.toUpperCase(), reverse: reverse.toUpperCase(), donor });
  }
  // Blank lines at the end of the file are no wells.
  const blank = (row) => row.forward === '' && row.reverse === '' && row.donor === '';
  while (rows.length > 0 && blank(rows.at(-1))) rows.pop();
  return rows;
}

/** Whether a row of the sheet is a well that takes reads: it has its two indices. */
export const isUsed = (row) => row.forward !== '' && row.reverse !== '';

/** The rows of the index sheet in a file (`sheetRows`), unpacked when it is gzip. */
export async function readSheet(blob) {
  const bytes = await bytesOf(blob, LARGEST_SHEET);
  if (bytes === null) throw new SheetRefused(`it holds more than ${sizeOf(LARGEST_SHEET)}, which no sheet of indices does`);
  let text;
  try {
    text = new TextDecoder('utf-8', { fatal: true, ignoreBOM: true }).decode(bytes);
  } catch {
    throw new SheetRefused('it is not text in UTF-8');
  }
  return sheetRows(text);
}
