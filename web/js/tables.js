// Reading the tables the program writes: tab-separated text, often
// compressed with gzip.

import { blockAt, blockedStream, isBlocked } from './bgzf.js';

/** A stream of the text in a blob, unpacked when it is gzip (blocked or not). */
async function textStream(blob) {
  const start = new Uint8Array(await blob.slice(0, 18).arrayBuffer());
  const packed = start[0] === 0x1f && start[1] === 0x8b;
  const bytes = isBlocked(start) ? blockedStream(blob) : packed ? blob.stream().pipeThrough(new DecompressionStream('gzip')) : blob.stream();
  return bytes.pipeThrough(new TextDecoderStream());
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
 * The name of the allele in a header line, as the program takes it
 * (`allele_name_of`): the first word, or, when that word is made of
 * fields separated by `|` (the headers of IMGT/GENE-DB,
 * `M99641|IGHV1-18*01|Homo sapiens|F|...`), the first of its fields that
 * has the form GENE*ALLELE.
 */
export function alleleNameOf(header) {
  const word = header.trim().split(/\s+/)[0];
  if (!word.includes('|')) return word;
  const named = word.split('|').find((field) => {
    const at = field.indexOf('*');
    return at > 0 && at < field.length - 1;
  });
  return named ?? word;
}

/**
 * The sequences of a FASTA file by name. The name is that of the allele
 * in the header line, as the program takes it.
 */
export async function readFasta(blob) {
  const sequences = new Map();
  let name = null;
  for (const line of (await textOf(blob)).split('\n')) {
    const text = line.trim();
    if (text.startsWith('>')) {
      name = alleleNameOf(text.slice(1));
      if (name) sequences.set(name, '');
    } else if (name && text !== '') sequences.set(name, sequences.get(name) + text.toUpperCase());
  }
  return sequences;
}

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

/** A number from a cell; empty and non-numeric cells give `null`. */
export function numberOf(cell) {
  if (cell === undefined || cell === null || cell === '') return null;
  const number = Number(cell);
  return Number.isFinite(number) ? number : null;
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
