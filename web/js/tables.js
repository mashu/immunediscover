// Reading the tables the program writes: tab-separated text, often
// compressed with gzip. The first line names the columns, every line
// after it that is not empty is a row, and a cell is the text between
// two tabs, as it stands in the file. The cases in tests/data/tables
// hold this reader and that of the program to the same cells.

import { blockAt, blockedStream, isBlocked } from './bgzf.js';

/** A stream of the bytes in a blob, unpacked when it is gzip (blocked or not). */
async function byteStream(blob) {
  const start = new Uint8Array(await blob.slice(0, 18).arrayBuffer());
  const packed = start[0] === 0x1f && start[1] === 0x8b;
  return isBlocked(start) ? blockedStream(blob) : packed ? blob.stream().pipeThrough(new DecompressionStream('gzip')) : blob.stream();
}

/** A stream of the text in a blob, unpacked when it is gzip. */
async function textStream(blob) {
  return (await byteStream(blob)).pipeThrough(new TextDecoderStream());
}

/**
 * The bytes of a blob, unpacked when it is gzip: for a small file that
 * is read as a whole. `null` when there are more than `most`.
 */
export async function bytesOf(blob, most = Infinity) {
  const reader = (await byteStream(blob)).getReader();
  const pieces = [];
  let length = 0;
  for (;;) {
    const { done, value } = await reader.read();
    if (done) break;
    length += value.length;
    if (length > most) {
      await reader.cancel();
      return null;
    }
    pieces.push(value);
  }
  const bytes = new Uint8Array(length);
  let at = 0;
  for (const piece of pieces) {
    bytes.set(piece, at);
    at += piece.length;
  }
  return bytes;
}

/**
 * Rows from the middle of a table written as blocked gzip: up to `limit`
 * rows that start at or after byte `inText` of the unpacked table.
 * `starts` is the index of the file (`readIndex`). The row that `inText`
 * falls into is left out, as its start is not known.
 */
export async function rowsFrom(blob, starts, inText, limit) {
  const block = blockAt(starts, inText);
  const reader = blockedStream(blob, block.inFile).pipeThrough(new TextDecoderStream()).getReader();
  const rows = [];
  let rest = '';
  // Bytes of the block before the place asked for, and the row cut there.
  let skip = inText - block.inText;
  let cut = block.inText > 0 || skip > 0;
  for (;;) {
    const { done, value } = await reader.read();
    if (done) break;
    let text = value;
    if (skip > 0) {
      const dropped = Math.min(skip, text.length);
      text = text.slice(dropped);
      skip -= dropped;
    }
    rest += text;
    let end;
    while ((end = rest.indexOf('\n')) >= 0) {
      const line = rest.slice(0, end).replace(/\r$/, '');
      rest = rest.slice(end + 1);
      if (cut) cut = false;
      else if (line !== '') rows.push(line.split('\t'));
      if (rows.length >= limit) {
        await reader.cancel();
        return rows;
      }
    }
  }
  return rows;
}

/**
 * How many rows a table holds under its header line, counted without
 * holding the table: its lines that are not empty, less one.
 */
export async function rowsIn(blob) {
  const reader = (await byteStream(blob)).getReader();
  let lines = 0;
  // Whether the line being read holds anything but the carriage return of its end.
  let filled = false;
  for (;;) {
    const { done, value } = await reader.read();
    if (done) break;
    for (const byte of value) {
      if (byte === 0x0a) {
        if (filled) lines += 1;
        filled = false;
      } else if (byte !== 0x0d) filled = true;
    }
  }
  if (filled) lines += 1;
  return Math.max(0, lines - 1);
}

/** The whole text of a blob, unpacked when it is gzip. */
export async function textOf(blob) {
  const reader = (await textStream(blob)).getReader();
  let text = '';
  for (;;) {
    const { done, value } = await reader.read();
    if (done) return text;
    text += value;
  }
}

/**
 * A table with a header line: `{ columns, rows, complete }`. Every row is
 * a list of strings. With `limit`, reading stops after that many rows and
 * `complete` says whether the table ended there.
 */
export async function readTable(blob, { limit = Infinity } = {}) {
  const reader = (await textStream(blob)).getReader();
  let columns = null;
  const rows = [];
  let rest = '';
  let complete = true;
  const take = (line) => {
    if (line.endsWith('\r')) line = line.slice(0, -1);
    if (columns === null) columns = line.split('\t');
    else if (line !== '') rows.push(line.split('\t'));
  };
  reading: for (;;) {
    const { done, value } = await reader.read();
    if (done) break;
    rest += value;
    let end;
    while ((end = rest.indexOf('\n')) >= 0) {
      if (rows.length >= limit) {
        complete = false;
        await reader.cancel();
        break reading;
      }
      take(rest.slice(0, end));
      rest = rest.slice(end + 1);
    }
  }
  if (complete && rest !== '') {
    if (rows.length >= limit) complete = false;
    else take(rest);
  }
  return { columns: columns ?? [], rows, complete };
}

/**
 * What to say of a file whose reading failed, as the middle of a
 * sentence: "could not be read", with the words of the browser where it
 * has any.
 */
export const notRead = (error) => `could not be read${error?.message ? ` (${error.message})` : ''}`;

/** The rows of a table as objects, the columns named in `wanted` only. */
export function records(table, wanted) {
  const at = wanted.map((name) => table.columns.indexOf(name));
  return table.rows.map((row) => {
    const record = {};
    wanted.forEach((name, i) => {
      record[name] = at[i] < 0 ? undefined : row[at[i]];
    });
    return record;
  });
}

// A whole number as the program writes one: digits, a minus sign for a
// negative number, no plus sign, no blank and no zeros in front.
const WHOLE = /^(0|-?[1-9]\d*)$/;
// A number with a decimal point or an exponent. The digits before them
// have no zeros in front either: `00.5` is what a name looks like.
const WITH_FRACTION = /^[+-]?(?:(0|[1-9]\d*)?\.\d*|(0|[1-9]\d*)(?=[eE]))(?:[eE][+-]?\d+)?$/;

/**
 * The number in a cell, where the cell is a number as the program
 * writes one and reads one: a whole number (`7`, `-3`) or a number with
 * a decimal point or an exponent (`0.5`, `1.0e-5`, `1e5`). Everything
 * else gives `null`: an empty cell, a blank, and what only looks like a
 * number and is a name to the program (`007`, `+5`, `0x1A`). So does a
 * number that cannot be drawn (`NaN`, `Inf`). The cases in
 * tests/data/cells hold this and the program to the same numbers.
 */
export function numberOf(cell) {
  if (typeof cell === 'number') return Number.isFinite(cell) ? cell : null;
  if (typeof cell !== 'string') return null;
  if (!WHOLE.test(cell) && !(WITH_FRACTION.test(cell) && /\d/.test(cell.split(/[eE]/)[0]))) return null;
  const number = Number(cell);
  return Number.isFinite(number) ? number : null;
}

/**
 * A number with many digits behind the point, shortened for reading to
 * four digits: four behind the point from 1 on (`12.3457`), the first
 * four that count below 1 (`0.001235`), and with an exponent where that
 * would be a row of zeros (`4.987e-22`). The file keeps every digit.
 */
export function shortened(number) {
  const size = Math.abs(number);
  if (size === 0) return '0';
  if (size >= 1) return size < 1e15 ? number.toFixed(4) : number.toExponential(3);
  return size >= 1e-4 ? number.toPrecision(4) : number.toExponential(3);
}

/** The column of the donors: its cells are names, whatever they look like (`007`, `1e5`). */
export const DONOR_COLUMN = 'case';

/**
 * Which columns of a table hold numbers, for setting and sorting them
 * as numbers: those in which every cell that is not empty is a number
 * (`numberOf`) and at least one is. The column of the donors never is:
 * the program reads it as names too.
 */
export function numericColumns(table) {
  return table.columns.map((column, at) => {
    if (column === DONOR_COLUMN) return false;
    const cells = table.rows.map((row) => row[at]).filter((cell) => cell !== undefined && cell !== '');
    return cells.length > 0 && cells.every((cell) => numberOf(cell) !== null);
  });
}

/** A count for people: 24871 gives "24,871". */
export function withThousands(number) {
  return Math.round(number).toLocaleString('en-US');
}

/** A size for people: 486748 gives "475 KB". */
export function sizeOf(bytes) {
  if (bytes < 1024) return `${bytes} B`;
  const units = ['KB', 'MB', 'GB'];
  let value = bytes / 1024;
  let unit = 0;
  while (value >= 1024 && unit < units.length - 1) {
    value /= 1024;
    unit += 1;
  }
  return `${value >= 100 ? value.toFixed(0) : value.toFixed(1)} ${units[unit]}`;
}
