// Reading the tables the program writes, by the rules by which the
// program reads them (src/io/tsv/): tab-separated text in UTF-8, often
// compressed with gzip, whatever the name of the file says.
//
// - A line ends with a line feed, or with a carriage return and a line
//   feed; the last line may lack its end. A carriage return that no line
//   feed follows is no line end and stands in no cell: a table with one
//   is refused. A byte order mark before the first line is no part of it.
// - The first line names the columns: every column has a name, and no
//   two have the same. An empty first line names none and is refused.
// - Every line after it is a row: one cell for every column, separated
//   by tabs. A cell is the text between two tabs, as it stands; a
//   quotation mark is a character like any other. A line with more or
//   fewer cells is refused, and so is an empty line in a table of
//   several columns; in a table of one column it is a row whose cell is
//   empty.
// - A line that repeats the first line of a table of several columns is
//   the first line of a second table written behind the first, and no
//   row.
// - Text that is not UTF-8 is refused with its line.
//
// A refused table is refused for the fault the program finds first, and
// the message names it. The index sheet is read by the same rules
// (`sheet.js`), and may be comma-separated besides. The cases in
// tests/data/tables and tests/data/wells hold this reader and that of the
// program to the same cells and the same refusals.

import { blockAt, blockedStream, isBlocked } from './bgzf.js';
import { RENAMED_COLUMNS, RENAMED_IN } from './columns.js';

/** A table the program refuses. Its message says why, as the end of a sentence ("line 3 has 4 cells, …"). */
export class TableRefused extends Error {}

const [TAB, FEED, RETURN, QUOTE, COMMA] = [0x09, 0x0a, 0x0d, 0x22, 0x2c];
const BYTE_ORDER_MARK = [0xef, 0xbb, 0xbf];
const UTF8 = new TextDecoder('utf-8', { fatal: true, ignoreBOM: true });

/** `1 cell`, `4 cells`. */
const counted = (number, one, many) => `${number} ${number === 1 ? one : many}`;

/**
 * What is wrong with a table, said as the program says it
 * (src/io/tsv/fault.rs). `where` is the line: "line 3".
 */
const fault = {
  carriageReturn: (where) => `${where} holds a carriage return that no line feed follows. A line ends with a line feed, or with a carriage return and a line feed; a file whose lines end with carriage returns alone (as old Mac programs wrote them) is read as one long line. Save the file again with Unix or Windows line ends`,
  notUtf8: (where) => `${where} is not written in UTF-8. The file was probably saved in another character set (Windows-1252 or Latin-1, as spreadsheet programs do on some computers). Save the file again as UTF-8 text`,
  noNames: () => 'the first line is empty. The first line of a table names its columns',
  emptyName: (position, columns) => `the first line names the columns, and the name of column ${position} of ${columns} is empty. Give every column a name (two separators that follow each other, or one at the end of the line, make a column without one)`,
  nameTwice: (name, first, second) => `the first line names two columns '${name}' (columns ${first} and ${second}). Every column needs a name of its own`,
  cells: (where, found, columns, tabs) => {
    const hint = !tabs ? 'Check that the file is complete, and that a cell with a comma in it stands in double quotes'
      : found < columns ? 'Check that the file is complete and that its cells are separated by tabs, not blanks'
        : 'Check that no cell holds a tab, and that no tab follows the last cell';
    return `${where} has ${counted(found, 'cell', 'cells')}, but the first line names ${counted(columns, 'column', 'columns')}. ${hint}`;
  },
  emptyLine: (where, columns) => `${where} is empty. In a table of ${columns} columns every line is a row with a cell for every column`,
  openQuote: (where) => `${where} has a cell that starts with a double quote and does not end with one. A cell in double quotes ends at the next double quote; write two for a double quote inside the cell`,
  afterQuote: (where) => `${where} has a cell that goes on after its closing double quote. A cell that starts with a double quote ends with one; write two for a double quote inside the cell`,
  tabInCell: (where) => `${where} holds a tab, although the cells of the file are separated by commas (its first line holds no tab). No cell can hold a tab: remove it, or save the whole file as tab-separated text`,
  noLines: () => 'the file is empty. A table has at least its first line, which names the columns',
};

/**
 * A line of a file as the rules see it: through its text where it is
 * UTF-8 (`TextLine`), through its bytes where it is not (`ByteLine`).
 * The rules look at the characters they cut at (tab, comma, quotation
 * mark, carriage return, '>', blanks), which are the same in both, and
 * take the text of a piece where the program takes it: a piece of a line
 * that is no UTF-8 is refused there, so that a line with two faults is
 * refused for the one the program finds first.
 */
class TextLine {
  constructor(text) {
    this.text = text;
    this.length = text.length;
  }

  /** The character at `at`, as a number (that of an ASCII character is its byte). */
  code(at) {
    return this.text.charCodeAt(at);
  }

  /** Where the next ASCII character `code` stands from `from` on, or -1. */
  find(code, from = 0) {
    return this.text.indexOf(String.fromCharCode(code), from);
  }

  /** The text from `from` up to `to`. */
  piece(from = 0, to = this.length) {
    return this.text.slice(from, to);
  }

  /** The line up to `to`. */
  upTo(to) {
    return new TextLine(this.text.slice(0, to));
  }
}

class ByteLine {
  constructor(bytes, notText) {
    this.bytes = bytes;
    this.length = bytes.length;
    this.notText = notText;
  }

  code(at) {
    return this.bytes[at];
  }

  find(code, from = 0) {
    return this.bytes.indexOf(code, from);
  }

  /** The text from `from` up to `to`; throws `notText()` where it is no UTF-8. */
  piece(from = 0, to = this.length) {
    try {
      return UTF8.decode(this.bytes.subarray(from, to));
    } catch {
      throw this.notText();
    }
  }

  upTo(to) {
    return new ByteLine(this.bytes.subarray(0, to), this.notText);
  }
}

/** Two pieces of bytes as one. */
function joined(first, second) {
  const both = new Uint8Array(first.length + second.length);
  both.set(first);
  both.set(second, first.length);
  return both;
}

/**
 * The lines of a text file, given in pieces of bytes (`push`, then
 * `end`), as the program cuts them: a line ends with a line feed, and a
 * carriage return right before the line feed belongs to the line end;
 * the last line may lack its end. A byte order mark at the start of the
 * file is no part of the first line (`fromStart: false` for bytes from
 * the middle of a file).
 *
 * Each line goes to `take(line, number, ended)`: the line without its
 * end, as a `TextLine` where it is UTF-8 and a `ByteLine` where it is
 * not (whose pieces throw `notText(number)`), its number from 1, and
 * whether a line feed ended it. `take` returns `false` to stop.
 */
export class LineCutter {
  constructor(take, notText, { fromStart = true } = {}) {
    this.take = take;
    this.notText = notText;
    this.rest = new Uint8Array(0);
    this.atStart = fromStart;
    this.number = 0;
    this.going = true;
  }

  /** Cut the lines that end in `bytes`. `false` once `take` has stopped. */
  push(bytes) {
    if (!this.going) return false;
    let data = this.rest.length === 0 ? bytes : joined(this.rest, bytes);
    if (this.atStart) {
      // The mark is told only once its three bytes are there.
      if (data.length < BYTE_ORDER_MARK.length) {
        this.rest = data;
        return true;
      }
      data = this.withoutMark(data);
    }
    const last = data.lastIndexOf(FEED);
    if (last < 0) {
      this.rest = data;
      return true;
    }
    this.rest = data.slice(last + 1);
    this.lines(data.subarray(0, last + 1));
    return this.going;
  }

  /** The file has ended: the last line, when no line feed ends it. */
  end() {
    if (!this.going) return;
    // A file shorter than the mark still holds lines that end.
    let data = this.atStart ? this.withoutMark(this.rest) : this.rest;
    this.rest = new Uint8Array(0);
    const last = data.lastIndexOf(FEED);
    if (last >= 0) {
      this.lines(data.subarray(0, last + 1));
      data = data.subarray(last + 1);
    }
    if (data.length > 0 && this.going) this.give(this.lineOf(data), false);
  }

  withoutMark(data) {
    this.atStart = false;
    return BYTE_ORDER_MARK.every((byte, at) => data[at] === byte) ? data.subarray(BYTE_ORDER_MARK.length) : data;
  }

  /** The lines of a block that ends with a line feed: decoded at once, or line by line where it is no UTF-8. */
  lines(block) {
    let text = null;
    try {
      text = UTF8.decode(block);
    } catch {
      // A line of the block is no UTF-8: each line is taken by itself.
    }
    if (text !== null) {
      for (let at = 0; at < text.length && this.going;) {
        const end = text.indexOf('\n', at);
        const stop = end > at && text.charCodeAt(end - 1) === RETURN ? end - 1 : end;
        this.give(new TextLine(text.slice(at, stop)), true);
        at = end + 1;
      }
      return;
    }
    for (let at = 0; at < block.length && this.going;) {
      const end = block.indexOf(FEED, at);
      const stop = end > at && block[end - 1] === RETURN ? end - 1 : end;
      this.give(this.lineOf(block.subarray(at, stop)), true);
      at = end + 1;
    }
  }

  /** The next line, as text where it is UTF-8. */
  lineOf(bytes) {
    try {
      return new TextLine(UTF8.decode(bytes));
    } catch {
      const number = this.number + 1;
      return new ByteLine(bytes, () => this.notText(number));
    }
  }

  give(line, ended) {
    this.number += 1;
    if (this.take(line, this.number, ended) === false) this.going = false;
  }
}

/**
 * The cells of a line of a tab-separated table: the text between two
 * tabs, as it stands; `null` for a cell without a character. A carriage
 * return in the line is refused.
 */
function cellsBetween(line, where) {
  const cells = [];
  const carriageReturn = line.find(RETURN);
  for (let from = 0; ;) {
    const tab = line.find(TAB, from);
    const end = tab < 0 ? line.length : tab;
    if (carriageReturn >= 0 && carriageReturn < end) throw new TableRefused(fault.carriageReturn(where()));
    cells.push(from === end ? null : line.piece(from, end));
    if (tab < 0) return cells;
    from = tab + 1;
  }
}

/**
 * The cells of a line of a comma-separated sheet: a cell that starts
 * with a double quote ends at the next double quote that is not doubled,
 * and holds the text between them, with two double quotes for one; after
 * the closing quote the cell ends. Any other cell is the text up to the
 * next comma. `null` for a cell without a character. A carriage return
 * or a tab in the line is refused.
 */
function cellsOfSheetLine(line, where) {
  if (line.find(RETURN) >= 0) throw new TableRefused(fault.carriageReturn(where()));
  if (line.find(TAB) >= 0) throw new TableRefused(fault.tabInCell(where()));
  const cells = [];
  for (let at = 0; ;) {
    if (line.code(at) === QUOTE) {
      const pieces = [];
      let from = at + 1;
      for (;;) {
        const mark = line.find(QUOTE, from);
        if (mark < 0) throw new TableRefused(fault.openQuote(where()));
        pieces.push([from, mark]);
        from = mark + 1;
        if (line.code(from) !== QUOTE) break;
        from += 1;
      }
      const text = pieces.map(([start, end]) => line.piece(start, end)).join('"');
      cells.push(text === '' ? null : text);
      if (from >= line.length) return cells;
      if (line.code(from) !== COMMA) throw new TableRefused(fault.afterQuote(where()));
      at = from + 1;
    } else {
      const comma = line.find(COMMA, at);
      const end = comma < 0 ? line.length : comma;
      cells.push(at === end ? null : line.piece(at, end));
      if (comma < 0) return cells;
      at = comma + 1;
    }
  }
}

/**
 * The rows of a table while its lines are read (`take`), by the rules at
 * the top of this file.
 *
 * `sheet`: the index sheet, whose cells are separated by tabs, or by
 * commas when its first line holds no tab, and in which an empty line is
 * a row of empty cells. `columns`: the names of the columns, for lines
 * from the middle of a table whose first line was read before. `where`:
 * how the line of a number is named in a message.
 */
class TableRows {
  constructor({ sheet = false, columns = null, where = (number) => `line ${number}` } = {}) {
    this.sheet = sheet;
    this.where = where;
    this.separator = TAB;
    this.columns = columns;
    this.firstLine = columns !== null && columns.length > 1 ? columns : null;
  }

  /**
   * The cells of the row that `line` (number `number`) is, `''` for an
   * empty one, or `null` for a line that is no row: the first line, and
   * a line that repeats it. Throws `TableRefused`.
   */
  take(line, number) {
    const where = () => this.where(number);
    if (this.columns === null) {
      this.namesFrom(line, where);
      return null;
    }
    const columns = this.columns.length;
    if (line.length === 0 && columns > 1) {
      if (!this.sheet) throw new TableRefused(fault.emptyLine(where(), columns));
      return new Array(columns).fill('');
    }
    const cells = this.cellsOf(line, where);
    if (cells.length !== columns) throw new TableRefused(fault.cells(where(), cells.length, columns, this.separator === TAB));
    if (this.firstLine !== null && cells.every((cell, at) => cell === this.firstLine[at])) return null;
    return cells.map((cell) => cell ?? '');
  }

  /** The file has ended. */
  end() {
    if (this.columns === null) throw new TableRefused(fault.noLines());
  }

  /** What is said of the line `number` where it is no UTF-8. */
  notText(number) {
    return new TableRefused(fault.notUtf8(this.where(number)));
  }

  cellsOf(line, where) {
    return this.separator === COMMA ? cellsOfSheetLine(line, where) : cellsBetween(line, where);
  }

  /** The names of the columns, from the first line: every column has one, and no two the same. */
  namesFrom(line, where) {
    if (this.sheet && line.find(TAB) < 0) this.separator = COMMA;
    const names = this.cellsOf(line, where);
    if (names.length === 1 && names[0] === null) throw new TableRefused(fault.noNames());
    names.forEach((name, at) => {
      if (name === null) throw new TableRefused(fault.emptyName(at + 1, names.length));
      const first = names.indexOf(name);
      if (first < at) throw new TableRefused(fault.nameTwice(name, first + 1, at + 1));
    });
    this.columns = names;
    this.firstLine = names.length > 1 ? names : null;
  }
}

/**
 * A table read whole from its bytes: `{ columns, rows }`, every row a
 * list of strings. With `sheet`, it is read as the index sheet is
 * (`TableRows`). Throws `TableRefused`.
 */
export function tableOf(bytes, { sheet = false } = {}) {
  const table = new TableRows({ sheet });
  const rows = [];
  const lines = new LineCutter((line, number) => {
    const cells = table.take(line, number);
    if (cells !== null) rows.push(cells);
  }, (number) => table.notText(number));
  lines.push(bytes);
  lines.end();
  table.end();
  return { columns: table.columns, rows };
}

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

/** Give the bytes of a stream to `lines` (a `LineCutter`) until it stops, then end it. */
async function cutStream(stream, lines, { skip = 0 } = {}) {
  const reader = stream.getReader();
  let left = skip;
  try {
    for (;;) {
      const { done, value } = await reader.read();
      if (done) break;
      const dropped = Math.min(left, value.length);
      left -= dropped;
      if (!lines.push(value.subarray(dropped))) {
        await reader.cancel();
        return;
      }
    }
  } catch (error) {
    reader.cancel().catch(() => {});
    throw error;
  }
  lines.end();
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
 * What to say of a table whose first line names `columns` when it has a
 * column under the name it had before version RENAMED_IN and not under
 * the new one, in the words of the program (`column_note` in
 * src/renamed.rs); null for any other table. The page reads no such
 * table: read as if it had the new names, it would show other donors,
 * or none.
 */
export function renamedNote(columns) {
  const found = RENAMED_COLUMNS.find(([old, now]) => columns.includes(old) && !columns.includes(now));
  if (!found) return null;
  const [old, now] = found;
  return `The column '${old}' is called '${now}' since immunediscover ${RENAMED_IN}, and the table is of an earlier version. Make it again with this version, or rename the column in the first line of the file`;
}

/**
 * Read a table from a blob without holding it: every row goes to
 * `each(cells)`, up to `limit` rows. Gives `{ columns, complete }`: the
 * names of the columns, and whether the table ended where reading
 * stopped. Throws `TableRefused` for a table the program refuses (as far
 * as it was read), and for one of an earlier version whose columns had
 * other names (`renamedNote`).
 */
async function scan(blob, each, { limit = Infinity } = {}) {
  const table = new TableRows();
  let rows = 0;
  let complete = true;
  const lines = new LineCutter((line, number) => {
    if (table.columns !== null && rows >= limit) {
      complete = false;
      return false;
    }
    const named = table.columns !== null;
    const cells = table.take(line, number);
    if (!named) {
      const note = renamedNote(table.columns);
      if (note) throw new TableRefused(`${note[0].toLowerCase()}${note.slice(1)}`);
    }
    if (cells !== null) {
      rows += 1;
      each(cells);
    }
    return true;
  }, (number) => table.notText(number));
  await cutStream(await byteStream(blob), lines);
  if (complete) table.end();
  return { columns: table.columns ?? [], complete };
}

/**
 * Rows from the middle of a table written as blocked gzip: up to `limit`
 * rows that start at or after byte `inText` of the unpacked table, read
 * by the rules of the table whose first line named `columns`. `starts`
 * is the index of the file (`readIndex`). The row that `inText` falls
 * into is left out, as its start is not known.
 */
export async function rowsFrom(blob, starts, inText, limit, columns) {
  const block = blockAt(starts, inText);
  const skip = inText - block.inText;
  let cut = block.inText > 0 || skip > 0;
  const table = new TableRows({ columns, where: () => 'a line of the part of the table chosen' });
  const rows = [];
  const lines = new LineCutter((line, number) => {
    if (cut) {
      cut = false;
      return true;
    }
    const cells = table.take(line, number);
    if (cells !== null) rows.push(cells);
    return rows.length < limit;
  }, (number) => table.notText(number), { fromStart: !cut });
  await cutStream(blockedStream(blob, block.inFile), lines, { skip });
  return rows;
}

/** How many rows a table holds under its first line, counted without holding the table, as `readTable` reads them. */
export async function rowsIn(blob) {
  let rows = 0;
  await scan(blob, () => {
    rows += 1;
  });
  return rows;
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
 * a list of strings, `''` for an empty cell. With `limit`, reading stops
 * after that many rows and `complete` says whether the table ended
 * there. Throws `TableRefused` for a table the program refuses.
 */
export async function readTable(blob, { limit = Infinity } = {}) {
  const rows = [];
  const { columns, complete } = await scan(blob, (cells) => rows.push(cells), { limit });
  return { columns, rows, complete };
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
// negative number, no plus sign, no blank and no zeros in front; and no
// more than a whole number of the program holds (64 bits). More digits
// are what a name looks like.
const WHOLE = /^(0|-?[1-9]\d*)$/;
const [SMALLEST_WHOLE, LARGEST_WHOLE] = [-(2n ** 63n), 2n ** 63n - 1n];
// A number with a decimal point or an exponent. The digits before them
// have no zeros in front either: `00.5` is what a name looks like.
const WITH_FRACTION = /^[+-]?(?:(0|[1-9]\d*)?\.\d*|(0|[1-9]\d*)(?=[eE]))(?:[eE][+-]?\d+)?$/;

/**
 * The number in a cell, where the cell is a number as the program
 * writes one and reads one (src/frame/infer.rs, src/frame/number.rs): a
 * whole number (`7`, `-3`) or a number with a decimal point or an
 * exponent (`0.5`, `1.0e-5`, `1e5`). Everything else gives `null`: an
 * empty cell, a blank, and what only looks like a number and is a name
 * to the program (`007`, `+5`, `0x1A`, a whole number of more than 64
 * bits). So does a number that no number is near to (`1e999`, and
 * `1e-999`, which is not zero and nearer to it than any number), and
 * one that cannot be drawn (`NaN`, `Inf`). The cases in tests/data/cells
 * hold this and the program to the same numbers.
 */
export function numberOf(cell) {
  if (typeof cell === 'number') return Number.isFinite(cell) ? cell : null;
  if (typeof cell !== 'string') return null;
  if (WHOLE.test(cell)) {
    const whole = BigInt(cell);
    return whole >= SMALLEST_WHOLE && whole <= LARGEST_WHOLE ? Number(whole) : null;
  }
  const mantissa = cell.split(/[eE]/)[0];
  if (!WITH_FRACTION.test(cell) || !/\d/.test(mantissa)) return null;
  const number = Number(cell);
  // Written with a digit that is not 0, it is not zero.
  if (number === 0 && /[1-9]/.test(mantissa)) return null;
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
export const DONOR_COLUMN = 'donor';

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

/** A share between 0 and 1 for people: 0.12 gives "12 %", 0.042 gives "4.2 %". */
export const percentOf = (share) => `${(100 * share).toFixed(share >= 0.0995 ? 0 : 1)} %`;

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
