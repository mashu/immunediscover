// Reading the tables the program writes: tab-separated text, often
// compressed with gzip. The first line names the columns, every line
// after it that is not empty is a row, and a cell is the text between
// two tabs, as it stands in the file. A cell that holds a tab, a
// quotation mark or a line end is written between quotation marks, with
// each mark in it doubled (`cellsOf`). The cases in tests/data/tables
// hold this reader and that of the program to the same cells.

import { blockAt, blockedStream, isBlocked } from './bgzf.js';

/**
 * The cells of one row of a table as it stands in the file, without its
 * line feed: a cell that begins with a quotation mark runs to the mark
 * that closes it, `""` in it is one mark, and tabs and line ends in it
 * are text; any other cell is the text up to the next tab, and a
 * carriage return at the end of the row is no part of it. `null` when
 * the row is not finished: a quoted cell is still open at its end.
 */
export function cellsOf(row) {
  const cells = [];
  let at = 0;
  for (;;) {
    if (row[at] === '"') {
      let text = '';
      let from = at + 1;
      for (;;) {
        const mark = row.indexOf('"', from);
        if (mark < 0) return null;
        text += row.slice(from, mark);
        if (row[mark + 1] !== '"') {
          at = mark + 1;
          break;
        }
        text += '"';
        from = mark + 2;
      }
      cells.push(text);
      // What stands between the closing mark and the next tab is no part of the cell.
      const tab = row.indexOf('\t', at);
      if (tab < 0) return cells;
      at = tab + 1;
    } else {
      const tab = row.indexOf('\t', at);
      if (tab < 0) {
        cells.push(row.slice(at).replace(/\r$/, ''));
        return cells;
      }
      cells.push(row.slice(at, tab));
      at = tab + 1;
    }
  }
}

/**
 * Rows of a table from its lines, one after the other: `take(line)`
 * gives the cells of the row that ends with that line, or `null` while
 * a quoted cell is still open and the row goes on in the next line, or
 * for a line that is empty. `open()` says whether a row was begun and
 * not finished.
 */
function rowReader() {
  let begun = null;
  return {
    take(line) {
      const row = begun === null ? line : `${begun}\n${line}`;
      const cells = cellsOf(row);
      begun = cells === null ? row : null;
      return cells === null || row === '' || row === '\r' ? null : cells;
    },
    open: () => begun !== null,
  };
}

/** Said of a table that ends inside a quoted cell. */
const UNCLOSED = 'a cell of the table begins with a quotation mark and is never closed';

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
  const lines = rowReader();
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
      const line = rest.slice(0, end);
      rest = rest.slice(end + 1);
      if (cut) cut = false;
      else {
        const cells = lines.take(line);
        if (cells) rows.push(cells);
      }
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
 * holding the table: its lines that are not empty, less one. A line end
 * inside a quoted cell (`cellsOf`) ends no row.
 */
export async function rowsIn(blob) {
  const reader = (await byteStream(blob)).getReader();
  const [TAB, FEED, RETURN, MARK] = [0x09, 0x0a, 0x0d, 0x22];
  let lines = 0;
  // Whether the row being read holds anything but the carriage return of its end.
  let filled = false;
  // Where in a cell the byte read last stands.
  let where = 'start';
  for (;;) {
    const { done, value } = await reader.read();
    if (done) break;
    for (const byte of value) {
      if (where === 'quoted') {
        if (byte === MARK) where = 'mark';
        continue;
      }
      if (where === 'mark' && byte === MARK) {
        where = 'quoted';
        continue;
      }
      if (byte === FEED) {
        if (filled) lines += 1;
        [filled, where] = [false, 'start'];
      } else if (byte === TAB) {
        [filled, where] = [true, 'start'];
      } else if (byte !== RETURN || where !== 'start') {
        filled = true;
        where = where === 'start' && byte === MARK ? 'quoted' : where === 'start' ? 'bare' : where === 'mark' ? 'after' : where;
      }
    }
  }
  if (where === 'quoted') throw new Error(UNCLOSED);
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
  const lines = rowReader();
  let rest = '';
  let complete = true;
  const take = (line) => {
    if (columns === null && !lines.open() && (line === '' || line === '\r')) {
      columns = [''];
      return;
    }
    const cells = lines.take(line);
    if (cells === null) return;
    if (columns === null) columns = cells;
    else rows.push(cells);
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
  if (complete && lines.open()) throw new Error(UNCLOSED);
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
