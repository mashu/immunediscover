// The files that page and program both read, read by the page.
//
// The cases in tests/data/ are such files with what they must give,
// written by hand. The readers of the page are held to them here, and
// the readers of the program in tests/wells_cases.rs: so the two make
// the same of every file. A case that is refused names its cause, and
// each reader must refuse it for that cause, in its own words. Every
// case is a test of its own, so that all that fail are reported.
//
//   node --test web/test/

import assert from 'node:assert/strict';
import { readFile, readdir } from 'node:fs/promises';
import { test } from 'node:test';

import { FastaRefused, allelesIn, knownAlleles, readFasta } from '../js/fasta.js';
import { isPlainName } from '../js/kept.js';
import { sheetTemplate } from '../js/platemodel.js';
import { SheetRefused, readSheet, sheetRows } from '../js/sheet.js';
import { TableRefused, numberOf, readTable, rowsIn } from '../js/tables.js';

const data = new URL('../../tests/data/', import.meta.url);

/** The causes for which the page refuses a table, and words of its message that name each. */
const TABLE_CAUSES = {
  'empty-file': /the file is empty/,
  'first-line-empty': /the first line is empty/,
  'column-without-name': /is empty\. Give every column a name/,
  'column-name-twice': /the first line names two columns/,
  cells: /but the first line names/,
  'empty-line': /is empty\. In a table of/,
  'carriage-return': /holds a carriage return that no line feed follows/,
  'not-utf8': /is not written in UTF-8/,
};

/** The causes for which the page refuses an index sheet: those of every table, the cells of a comma-separated sheet, and what a row must hold. */
const SHEET_CAUSES = {
  ...TABLE_CAUSES,
  'open-quote': /starts with a double quote and does not end with one/,
  'after-quote': /goes on after its closing double quote/,
  'tab-in-comma-sheet': /although the cells of the file are separated by commas/,
  'sheet-columns': /must name exactly the columns/,
  'not-a-base': /is no base/,
  'half-a-pair': /index but no/,
  'no-donor': /has indices but no donor/,
  'renamed-column': /The column 'case' is called 'donor' since immunediscover 0\.18\.0/,
  'blank-beside': /which differ only in blanks before or after the name/,
  'same-pair': /have the same pair of indices/,
  'not-told-apart': /cannot be told apart: a read that carries/,
};

/** The causes for which the page refuses a FASTA file of known alleles. */
const FASTA_CAUSES = {
  'carriage-return': /holds a carriage return inside it/,
  'not-fasta': /stands before the first name/,
  'blank-before-mark': /has a blank before its '>'/,
  'mark-inside': /has a '>' inside a line of bases/,
  'not-text': /is not text in UTF-8/,
  'no-name': /has no name/,
  'no-gene': /names no gene/,
  'no-sequence': /has no sequence/,
  'not-a-base': /which is no base/,
  'name-twice': /stands a second time/,
};

/**
 * The cases of a folder: for every `<case><ending>`, the bytes of the
 * file of the case (the other file of that name before the first dot)
 * and what is expected of it.
 */
async function casesOf(folder, ending) {
  const from = new URL(`${folder}/`, data);
  const names = (await readdir(from)).sort();
  const stem = (name) => name.split('.')[0];
  const cases = [];
  for (const name of names.filter((other) => other.endsWith(ending))) {
    const files = names.filter((other) => !other.endsWith(ending) && stem(other) === stem(name));
    assert.equal(files.length, 1, `${name}: one file for the case`);
    const expected = JSON.parse(await readFile(new URL(name, from), 'utf8'));
    assert.equal(typeof expected.about, 'string', `${name} says what it is about`);
    assert.ok(expected.refused === undefined || (expected.refused === true && typeof expected.cause === 'string'), `${name}: a case says "refused": true and its cause, or neither`);
    cases.push({ name: files[0], bytes: await readFile(new URL(files[0], from)), expected });
  }
  return cases;
}

/** That a reading was refused as `kind` (no other fault of the reader passes for it) for the cause the case names. */
async function refusedFor(reading, kind, causes, { name, expected }) {
  const words = causes[expected.cause];
  assert.ok(words, `${name}: the cause ${JSON.stringify(expected.cause)} is none of this folder`);
  await assert.rejects(reading, (error) => {
    assert.ok(error instanceof kind, `${name} is refused, but not as the page refuses such a file: ${error}`);
    assert.match(error.message, words, `${name} is refused, but not for the cause ${expected.cause}: ${expected.about}`);
    return true;
  }, `${name} is taken, and must be refused: ${expected.about}`);
}

test('an index sheet gives the wells of the shared cases', async (t) => {
  const cases = await casesOf('wells', '.wells.json');
  assert.ok(cases.length >= 30, `only ${cases.length} cases were found`);
  for (const one of cases) {
    const { name, bytes, expected } = one;
    await t.test(name, async () => {
      if (expected.refused) return refusedFor(readSheet(new Blob([bytes])), SheetRefused, SHEET_CAUSES, one);
      const rows = await readSheet(new Blob([bytes]));
      const wells = rows.map((row, at) => ({ well: at + 1, forward_index: row.forward, reverse_index: row.reverse, donor: row.donor }));
      assert.deepEqual(wells, expected.wells, `${name}: ${expected.about}`);
    });
  }
});

test('the sheet the page offers to fill in is one of the shared cases', async () => {
  const template = await readFile(new URL('wells/template.tsv', data), 'utf8');
  assert.equal(sheetTemplate(), template);
});

test('a sheet that is refused says which row or line is at fault, and why', () => {
  const header = 'forward_index\treverse_index\tdonor\n';
  const said = (text) => {
    try {
      sheetRows(text);
    } catch (error) {
      assert.ok(error instanceof SheetRefused, String(error));
      return error.message;
    }
    return assert.fail(`taken: ${JSON.stringify(text)}`);
  };
  // The row is counted as the well is: a blank line before it counts.
  assert.equal(said(`${header}AACC\tAAAC\tD1\n\nAC-C\tAACA\tD3\n`), "row 3 has the forward index 'AC-C', and '-' is no base");
  assert.equal(said(`${header}AACC\tAAUC\tD1\n`), "row 1 has the reverse index 'AAUC', and 'U' is no base");
  assert.equal(said(`${header}AACC\t\tD1\n`), 'row 1 has a forward index but no reverse index');
  assert.equal(said(`${header}\tAAAC\tD1\n`), 'row 1 has a reverse index but no forward index');
  assert.equal(said(`${header}AACC\tAAAC\tD1\nACAC\tAACA\t\n`), 'row 2 has indices but no donor');
  // A donor of blanks is none, whichever blanks: those of Unicode, as the program trims them.
  for (const blank of [' ', ' ', ' ', '\u0085']) assert.equal(said(`${header}AACC\tAAAC\t${blank}\n`), 'row 1 has indices but no donor');
  // A row with a cell too many or too few breaks the rules of every table, which count lines.
  assert.match(said(`${header}AACC\tAAAC\tD1\tnote\n`), /^line 2 has 4 cells, but the first line names 3 columns\./);
  assert.match(said(`${header}AACC\tAAAC\tD1\n\nAACA\tAAAC\n`), /^line 4 has 2 cells, but the first line names 3 columns\./);
  // The first line names the columns: an empty line before it is no line to pass over.
  assert.match(said(`\n${header}AACC\tAAAC\tD1\n`), /^the first line is empty\./);
  // A letter that only looks like a base is none: the Kelvin sign is not K.
  assert.match(said(`${header}AAC\u212a\tAAAC\tD1\n`), /is no base$/);
  // No name of a donor is repeated in the reason.
  assert.doesNotMatch(said(`${header}AC-C\tAACA\tsecret-donor\n`), /secret-donor/);
  assert.throws(() => sheetRows('forward\treverse\tdonor\nAACC\tAAAC\tD1\n'), /its first line must name exactly the columns forward_index, reverse_index, donor, in this order, separated by tabs or by commas; it names: forward, reverse, donor/);
  // Tabs, or commas when the first line holds no tab: a tab in the first line decides, however many commas stand beside it.
  assert.deepEqual(sheetRows('forward_index\treverse_index\tdonor\nAACC\tAAAC\tSmith, J, and A\n'), [{ forward: 'AACC', reverse: 'AAAC', donor: 'Smith, J, and A' }]);
});

test('a FASTA file gives the known alleles of the shared cases', async (t) => {
  const cases = await casesOf('alleles', '.alleles.json');
  assert.ok(cases.length >= 21, `only ${cases.length} cases were found`);
  for (const one of cases) {
    const { name, bytes, expected } = one;
    await t.test(name, async () => {
      if (expected.refused) return refusedFor(readFasta(new Blob([bytes])), FastaRefused, FASTA_CAUSES, one);
      // In the order of the file, as the program lists them.
      const alleles = [...await readFasta(new Blob([bytes]))].map(([allele, sequence]) => ({ name: allele, sequence }));
      assert.deepEqual(alleles, expected.alleles, `${name}: ${expected.about}`);
    });
  }
});

test('a FASTA file that is refused says which line or allele is at fault, and the views are given the sentence', async () => {
  const said = (text) => {
    try {
      allelesIn(text);
    } catch (error) {
      assert.ok(error instanceof FastaRefused, String(error));
      return error.message;
    }
    return assert.fail(`taken: ${JSON.stringify(text)}`);
  };
  // The line is counted as an editor counts it: the empty line before it counts.
  assert.equal(said('\nCAGG\n>IGHV1-2*02\nCAGG\n'), "line 2 stands before the first name: a FASTA file begins with a name after '>', followed by its sequence");
  assert.equal(said('>IGHV1-2*02\nCAGG\n>\nCAGT\n'), "the allele in line 3 has no name: a name is written directly after the '>'");
  assert.equal(said('>IGHV1-2*02\n>IGHV1-2*04\nCAGT\n'), 'the allele IGHV1-2*02 in line 1 has no sequence');
  assert.equal(said('>IGHV1-2*02\nCAGG\n>IGHV1-2*02\nCAGT\n'), 'the name IGHV1-2*02 stands a second time in line 3, for another sequence than in line 1');
  assert.equal(said('>IGHV1-2*02\nCAGG\n\n>IGHV1-2*02 again\ncagg\n'), 'the name IGHV1-2*02 stands a second time in line 4, with the sequence it has in line 1: a database names every allele once');
  assert.equal(said('>IGHV1-2*02\nCAGG\n>*04\nCAGT\n'), "the name *04 in line 3 names no gene: nothing stands before its '*'");
  // The letter is named with its place, counted in letters, and the record with its line.
  assert.equal(said('>A*01\nACGT\n>B*01\nACGT\nAéRT\n'), "the sequence of the allele B*01 in line 3 holds 'é' (its letter 6), which is no base: a sequence is written with A, C, G, T and N");
  assert.match(said('>A*01\nCA GT\n'), /holds ' ' \(its letter 3\), which is no base/);
  // Blanks around the bases of a line are no part of the sequence; only the letters a to z are raised to upper case.
  assert.deepEqual([...allelesIn('>IGHV1-2*02\n  CAGG\t\ncagtn  \n')], [['IGHV1-2*02', 'CAGGCAGTN']]);
  // A carriage return ends a line only before a line feed, or at the end of the file.
  assert.deepEqual([...allelesIn('>A*01\r\nACGT\r')], [['A*01', 'ACGT']]);
  assert.match(said('>A*01\rACGT\r\n'), /^line 1 holds a carriage return inside it/);
  // An empty file holds no allele.
  assert.deepEqual([...allelesIn('')], []);

  const taken = await knownAlleles('IGHV.fasta', new Blob(['>IGHV1-2*02\ncagg\n']));
  assert.deepEqual([...taken.alleles], [['IGHV1-2*02', 'CAGG']]);
  assert.equal(taken.why, null);
  const refused = await knownAlleles('IGHV.fasta', new Blob(['>IGHV1-2*02\nCAGG\n>IGHV1-2*02\nCAGT\n']));
  assert.deepEqual(refused, { alleles: null, why: 'The known alleles in IGHV.fasta are not shown: the name IGHV1-2*02 stands a second time in line 3, for another sequence than in line 1.' });
  // A line that is no UTF-8 is named, and a line is refused for the fault the program finds first: a '>' after blanks before the bytes that are no text.
  const bytes = (text) => new Blob([Uint8Array.from(text, (letter) => letter.charCodeAt(0))]);
  assert.match((await knownAlleles('IGHV.fasta', bytes('>A*01\nCAGT\n  >B*01 \xe9\n'))).why, /: line 3 has a blank before its '>'/);
  assert.match((await knownAlleles('IGHV.fasta', bytes('>A*01\nCAGT\n  CA\xe9>GT\n'))).why, /: line 3 has a '>' inside a line of bases/);
  const latin1 = await knownAlleles('IGHV.fasta', bytes('>A*01\nAC\n>B*01 \xe9\nAC\n'));
  assert.equal(latin1.why, 'The known alleles in IGHV.fasta are not shown: line 3 is not text in UTF-8: it holds bytes that are no letters.');
  // A file that cannot be unpacked is not passed over in silence either.
  const broken = await knownAlleles('IGHV.fasta.gz', new Blob([new Uint8Array([0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 3, 1, 2, 3])]));
  assert.equal(broken.alleles, null);
  assert.match(broken.why, /^The known alleles in IGHV\.fasta\.gz are not shown: the file could not be read( \(.+\))?\.$/);
});

test('a table gives the cells of the shared cases', async (t) => {
  const cases = await casesOf('tables', '.table.json');
  assert.ok(cases.length >= 8, `only ${cases.length} cases were found`);
  for (const one of cases) {
    const { name, bytes, expected } = one;
    await t.test(name, async () => {
      if (expected.refused) {
        await refusedFor(readTable(new Blob([bytes])), TableRefused, TABLE_CAUSES, one);
        // Rows are not counted in a table that is not read.
        return refusedFor(rowsIn(new Blob([bytes])), TableRefused, TABLE_CAUSES, one);
      }
      const table = await readTable(new Blob([bytes]));
      assert.deepEqual(table.columns, expected.columns, `${name}: ${expected.about}`);
      assert.deepEqual(table.rows, expected.rows, `${name}: ${expected.about}`);
      assert.equal(table.complete, true, name);
      // And as many rows are counted as are read.
      assert.equal(await rowsIn(new Blob([bytes])), expected.rows.length, name);
    });
  }
});

test('a table is read in part where asked, and a fault after that part is not seen', async () => {
  const table = new Blob(['donor\tnote\nD1\t"open\nD2\tx\ty\n']);
  assert.deepEqual(await readTable(table, { limit: 1 }), { columns: ['donor', 'note'], rows: [['D1', '"open']], complete: false });
  await assert.rejects(readTable(table), /line 3 has 3 cells, but the first line names 2 columns/);
  // The first line is read, whatever the limit.
  assert.deepEqual(await readTable(new Blob(['donor\tnote\n']), { limit: 0 }), { columns: ['donor', 'note'], rows: [], complete: true });
  assert.deepEqual(await readTable(new Blob(['donor\tnote\nD1\tx\n']), { limit: 0 }), { columns: ['donor', 'note'], rows: [], complete: false });
  // A table read in pieces of a few bytes is the same table: the pieces end in the middle of lines and of letters.
  const bytes = new TextEncoder().encode('\ufeffdonor\tnote\r\nÅsa\tµ\r\nwell\t"x"\n');
  const pieces = new ReadableStream({
    start(controller) {
      for (let at = 0; at < bytes.length; at += 2) controller.enqueue(bytes.slice(at, at + 2));
      controller.close();
    },
  });
  const inPieces = await new Response(pieces).blob();
  assert.deepEqual(await readTable(inPieces), { columns: ['donor', 'note'], rows: [['Åsa', 'µ'], ['well', '"x"']], complete: true });
  // A file shorter than a byte order mark is cut into lines all the same.
  assert.deepEqual(await readTable(new Blob(['a\n'])), { columns: ['a'], rows: [], complete: true });
  assert.deepEqual(await readTable(new Blob(['a\nb'])), { columns: ['a'], rows: [['b']], complete: true });
  await assert.rejects(readTable(new Blob(['\n'])), (error) => error instanceof TableRefused && /^the first line is empty\./.test(error.message));
  assert.throws(() => allelesIn('>'), /the allele in line 1 has no name/);
  assert.throws(() => allelesIn('>\n'), /the allele in line 1 has no name/);
});

test('a cell is the number of the shared cases', async () => {
  const expected = JSON.parse(await readFile(new URL('cells/numbers.json', data), 'utf8'));
  assert.equal(typeof expected.about, 'string');
  assert.ok(expected.cells.length >= 46, `only ${expected.cells.length} cells were found`);
  const wrong = expected.cells.filter(({ cell, number }) => numberOf(cell) !== number)
    .map(({ cell, number }) => `the cell ${JSON.stringify(cell)} is read as ${numberOf(cell)}, and is ${number}`);
  // Zero with a minus sign is zero.
  assert.deepEqual(wrong, []);
  // A cell the table does not have holds nothing, and a number is the number it is.
  assert.equal(numberOf(undefined), null);
  assert.equal(numberOf(null), null);
  assert.equal(numberOf(7), 7);
  assert.equal(numberOf(Number.NaN), null);
});

test('the page keeps files under the names the folder of the server takes, as in the shared cases', async () => {
  // The same cases hold the server to its rule (serve/folder.rs).
  const { names } = JSON.parse(await readFile(new URL('names/names.json', data), 'utf8'));
  assert.ok(names.length >= 30, `only ${names.length} names were found`);
  for (const { name, plain, why } of names) assert.equal(isPlainName(name), plain, `${JSON.stringify(name)}: ${why}`);
});

test('a table of an earlier version, with a column under its old name, is refused with the name it has now', async () => {
  const said = "the column 'case' is called 'donor' since immunediscover 0.18.0, and the table is of an earlier version. Make it again with this version, or rename the column in the first line of the file";
  await assert.rejects(readTable(new Blob(['well\tcase\tallele_name\n1\tD1\tA*01\n'])), (error) => error instanceof TableRefused && error.message === said);
  await assert.rejects(rowsIn(new Blob(['well\tother_case\n1\tD1\n'])), (error) => error instanceof TableRefused && /'other_case' is called 'other_donor'/.test(error.message));
  // Beside the new name, the old one is a column like any other.
  assert.deepEqual((await readTable(new Blob(['donor\tcase\nD1\tx\n']))).columns, ['donor', 'case']);
});
