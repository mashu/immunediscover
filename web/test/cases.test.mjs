// The files that page and program both read, read by the page.
//
// The cases in tests/data/ are such files with what they must give,
// written by hand. The readers of the page are held to them here, and
// the readers of the program in tests/wells_cases.rs: so the two make
// the same of every file.
//
//   node --test web/test/

import assert from 'node:assert/strict';
import { readFile, readdir } from 'node:fs/promises';
import { test } from 'node:test';

import { FastaRefused, allelesIn, knownAlleles, readFasta } from '../js/fasta.js';
import { isPlainName } from '../js/kept.js';
import { sheetTemplate } from '../js/platemodel.js';
import { SheetRefused, readSheet, sheetRows } from '../js/sheet.js';
import { cellsOf, numberOf, readTable, rowsIn } from '../js/tables.js';

const data = new URL('../../tests/data/', import.meta.url);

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
    cases.push({ name: files[0], bytes: await readFile(new URL(files[0], from)), expected });
  }
  return cases;
}

test('an index sheet gives the wells of the shared cases', async () => {
  const cases = await casesOf('wells', '.wells.json');
  assert.ok(cases.length >= 30, `only ${cases.length} cases were found`);
  for (const { name, bytes, expected } of cases) {
    if (expected.refused === true) {
      // Refused as a sheet, with a reason: no other fault of the reader passes for it.
      await assert.rejects(readSheet(new Blob([bytes])), (error) => error instanceof SheetRefused && error.message.length > 0, `${name}: ${expected.about}`);
      continue;
    }
    const rows = await readSheet(new Blob([bytes]));
    const wells = rows.map((row, at) => ({ well: at + 1, forward_index: row.forward, reverse_index: row.reverse, case: row.donor }));
    assert.deepEqual(wells, expected.wells, `${name}: ${expected.about}`);
  }
});

test('the sheet the page offers to fill in is one of the shared cases', async () => {
  const template = await readFile(new URL('wells/template.tsv', data), 'utf8');
  assert.equal(sheetTemplate(), template);
});

test('a sheet that is refused says which row is at fault, and why', () => {
  const header = 'forward_index\treverse_index\tcase\n';
  const said = (rows) => {
    try {
      sheetRows(header + rows);
    } catch (error) {
      assert.ok(error instanceof SheetRefused, String(error));
      return error.message;
    }
    return assert.fail(`taken: ${JSON.stringify(rows)}`);
  };
  // The row is counted as the well is: a blank line before it counts.
  assert.equal(said('AACC\tAAAC\tD1\n\nAC-C\tAACA\tD3\n'), "row 3 has the forward index 'AC-C', and '-' is no base");
  assert.equal(said('AACC\tAAUC\tD1\n'), "row 1 has the reverse index 'AAUC', and 'U' is no base");
  assert.equal(said('AACC\t\tD1\n'), 'row 1 has a forward index but no reverse index');
  assert.equal(said('\tAAAC\tD1\n'), 'row 1 has a reverse index but no forward index');
  assert.equal(said('AACC\tAAAC\tD1\nACAC\tAACA\t\n'), 'row 2 has indices but no donor');
  assert.equal(said('AACC\tAAAC\tD1\tnote\n'), 'row 1 has 4 cells, and a row has three: the two indices and the donor');
  // A letter that only looks like a base is none: the Kelvin sign is not K.
  assert.match(said('AACK\tAAAC\tD1\n'), /is no base$/);
  // No name of a donor is repeated in the reason.
  assert.doesNotMatch(said('AC-C\tAACA\tsecret-donor\n'), /secret-donor/);
  assert.throws(() => sheetRows('forward\treverse\tdonor\nAACC\tAAAC\tD1\n'), /its first line must name exactly the columns forward_index, reverse_index, case, in this order, separated by tabs or by commas; it names: forward, reverse, donor/);
});

test('a FASTA file gives the known alleles of the shared cases', async () => {
  const cases = await casesOf('alleles', '.alleles.json');
  assert.ok(cases.length >= 21, `only ${cases.length} cases were found`);
  for (const { name, bytes, expected } of cases) {
    if (expected.refused === true) {
      await assert.rejects(readFasta(new Blob([bytes])), (error) => error instanceof FastaRefused && error.message.length > 0, `${name}: ${expected.about}`);
      continue;
    }
    // In the order of the file, as the program lists them.
    const alleles = [...await readFasta(new Blob([bytes]))].map(([allele, sequence]) => ({ name: allele, sequence }));
    assert.deepEqual(alleles, expected.alleles, `${name}: ${expected.about}`);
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
  assert.equal(said('>IGHV1-2*02\nCAGG\n>\nCAGT\n'), "record 2 has no name after its '>'");
  assert.equal(said('>IGHV1-2*02\n>IGHV1-2*04\nCAGT\n'), 'the allele IGHV1-2*02 has no sequence');
  assert.equal(said('>IGHV1-2*02\nCAGG\n>IGHV1-2*02\nCAGT\n'), 'the name IGHV1-2*02 stands for two different sequences');
  // Blanks before the bases of a line are kept, as the program keeps them: such an allele is no allele of a read.
  assert.deepEqual([...allelesIn('>IGHV1-2*02\n  CAGG\nca gt  \n')], [['IGHV1-2*02', '  CAGGCA GT']]);
  // Only the letters a to z are raised to upper case.
  assert.deepEqual([...allelesIn('>x\nacgtµß\n')], [['x', 'ACGTµß']]);
  // An empty file holds no allele.
  assert.deepEqual([...allelesIn('')], []);

  const taken = await knownAlleles('IGHV.fasta', new Blob(['>IGHV1-2*02\ncagg\n']));
  assert.deepEqual([...taken.alleles], [['IGHV1-2*02', 'CAGG']]);
  assert.equal(taken.why, null);
  const refused = await knownAlleles('IGHV.fasta', new Blob(['>IGHV1-2*02\nCAGG\n>IGHV1-2*02\nCAGT\n']));
  assert.deepEqual(refused, { alleles: null, why: 'The known alleles in IGHV.fasta are not shown: the name IGHV1-2*02 stands for two different sequences.' });
  // A file that cannot be unpacked is not passed over in silence either.
  const broken = await knownAlleles('IGHV.fasta.gz', new Blob([new Uint8Array([0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 3, 1, 2, 3])]));
  assert.equal(broken.alleles, null);
  assert.match(broken.why, /^The known alleles in IGHV\.fasta\.gz are not shown: the file could not be read( \(.+\))?\.$/);
});

test('a table gives the cells of the shared cases', async () => {
  const cases = await casesOf('tables', '.table.json');
  assert.ok(cases.length >= 8, `only ${cases.length} cases were found`);
  for (const { name, bytes, expected } of cases) {
    const table = await readTable(new Blob([bytes]));
    assert.deepEqual(table.columns, expected.columns, `${name}: ${expected.about}`);
    assert.deepEqual(table.rows, expected.rows, `${name}: ${expected.about}`);
    assert.equal(table.complete, true, name);
    // And as many rows are counted as are read.
    assert.equal(await rowsIn(new Blob([bytes])), expected.rows.length, name);
  }
});

test('a table that ends inside a quoted cell is not read', async () => {
  // The program refuses such a table too ("unterminated quoted field").
  const unclosed = new Blob(['case\tnote\nD1\t"never closed\nD2\tx\n']);
  await assert.rejects(readTable(unclosed), /a cell of the table begins with a quotation mark and is never closed/);
  await assert.rejects(rowsIn(unclosed), /never closed/);
  // Read in part, the rows before it are there.
  assert.deepEqual(await readTable(new Blob(['case\nD1\n"open\n']), { limit: 1 }), { columns: ['case'], rows: [['D1']], complete: false });
  // A cell of its own text is read in one piece; marks inside a cell that does not begin with one are text.
  assert.deepEqual(cellsOf('"a\tb"\tc"d\t"e""f"x\r'), ['a\tb', 'c"d', 'e"f']);
  assert.equal(cellsOf('"open\tstill'), null);
});

test('a cell is the number of the shared cases', async () => {
  const expected = JSON.parse(await readFile(new URL('cells/numbers.json', data), 'utf8'));
  assert.equal(typeof expected.about, 'string');
  assert.ok(expected.cells.length >= 46, `only ${expected.cells.length} cells were found`);
  for (const { cell, number } of expected.cells) {
    const read = numberOf(cell);
    // Zero with a minus sign is zero.
    assert.ok(read === number, `the cell ${JSON.stringify(cell)} is read as ${read}, and is ${number}`);
  }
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
