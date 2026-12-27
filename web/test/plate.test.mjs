// The plate: which donor stands on which well, gathered from the index
// sheet and the tables the steps write.
//
//   node --test web/test/

import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import { test } from 'node:test';

import { donorsOfPlate, listOf } from '../js/excluded.js';
import { METRICS, PlateModel, placeOf, plateFrom, totals, wellOf } from '../js/platemodel.js';
import { RULE, inWords } from '../js/spill.js';
import { MEANING, besideWell, keyOf, nearlyAsLikely, spillOn, wellsBehind } from '../js/spillview.js';
import { readTable } from '../js/tables.js';

/** A table as the program writes it, from its lines of cells. */
const table = (lines) => readTable(new Blob([`${lines.map((line) => line.join('\t')).join('\n')}\n`]));
const sheetOf = (text) => ({ name: 'indices.tsv', blob: new Blob([text]) });
const HEADER = 'forward_index\treverse_index\tdonor\n';
const laidOut = (model) => [...model.wells.values()].sort((a, b) => a.well - b.well).map((well) => [well.well, well.place.name, well.donor, well.forward, well.reverse, well.reads]);

test('a blank line in the index sheet leaves every later donor on its well', async () => {
  // Rows 1 to 6 of the sheet: D1, a blank line, D3, a row that is named
  // but not used, D5, and D6, which is in use and was given no read.
  const sheet = `${HEADER}AACC\tAAAC\tD1\n\nCAAC\tCAAA\tD3\n\t\tB7\nACCA\tCCAC\tD5\nCACA\tCACC\tD6\n`;
  // The table of wells, as the program writes it for that sheet: one row
  // for every well that was given reads, numbered by the row of the sheet.
  const wells = await table([
    ['well', 'donor', 'forward_index', 'reverse_index', 'count', 'mean_length'],
    [1, 'D1', 'AACC', 'AAAC', 100, 300.0],
    [3, 'D3', 'CAAC', 'CAAA', 80, 300.0],
    [5, 'D5', 'ACCA', 'CCAC', 60, 300.0],
  ]);
  const { model, notes } = await plateFrom({ wells, sheet: sheetOf(sheet) });
  assert.deepEqual(notes, []);
  assert.deepEqual(laidOut(model), [
    [1, 'A1', 'D1', 'AACC', 'AAAC', 100],
    [3, 'A3', 'D3', 'CAAC', 'CAAA', 80],
    [5, 'A5', 'D5', 'ACCA', 'CCAC', 60],
    [6, 'A6', 'D6', 'CACA', 'CACC', 0],
  ]);
  // The blank line and the row without indices are places of the plate that hold no well.
  assert.equal(model.wells.has(2), false);
  assert.equal(model.wells.has(4), false);
  // Four wells are in use, and one of them was given no read.
  const plate = totals(model);
  assert.deepEqual([plate.wells, plate.empty, plate.reads], [4, 1, 240]);

  // The same with the lines of a spreadsheet: commas, carriage returns, a byte order mark.
  const fromSpreadsheet = await plateFrom({ wells, sheet: sheetOf(`﻿${sheet.replaceAll('\t', ',').replaceAll('\n', '\r\n')}`) });
  assert.deepEqual(fromSpreadsheet.notes, []);
  assert.deepEqual(laidOut(fromSpreadsheet.model), laidOut(model));

  // Without the table of wells the sheet still says where its donors
  // stand; how many reads they were given is then not known.
  const sheetAlone = await plateFrom({ sheet: sheetOf(sheet) });
  assert.deepEqual(laidOut(sheetAlone.model).map(([well, place, donor, , , reads]) => [well, place, donor, reads]), [
    [1, 'A1', 'D1', undefined], [3, 'A3', 'D3', undefined], [5, 'A5', 'D5', undefined], [6, 'A6', 'D6', undefined]]);
  assert.equal(METRICS.find((metric) => metric.id === 'reads').value(sheetAlone.model.wells.get(6)), null);
});

test('a sheet that is not the one the reads were split by moves no donor', async () => {
  const wells = await table([
    ['well', 'donor', 'forward_index', 'reverse_index', 'count', 'mean_length'],
    [1, 'D1', 'AACC', 'AAAC', 100, 300.0],
    [3, 'D3', 'CAAC', 'CAAA', 80, 300.0],
  ]);
  const fromTable = [[1, 'A1', 'D1', 'AACC', 'AAAC', 100], [3, 'A3', 'D3', 'CAAC', 'CAAA', 80]];
  const shown = async (rows) => {
    const { model, notes } = await plateFrom({ wells, sheet: sheetOf(HEADER + rows) });
    // Whatever the sheet says now, the wells are those the reads were given to.
    assert.deepEqual(laidOut(model), fromTable);
    assert.equal(notes.length, 1);
    return notes[0];
  };
  // The blank line was taken out of the sheet after the reads were split: D3 now stands in row 2.
  assert.equal(await shown('AACC\tAAAC\tD1\nCAAC\tCAAA\tD3\n\t\tB7\n'),
    'The index sheet indices.tsv is not the sheet the reads were split by: well 3 was given the reads of D3, with the indices CAAC and CAAA, and its row of the sheet has no indices. The plate shows the wells that were given reads. Split the reads into donors again to see the wells of this sheet.');
  // Another donor in the row of a well.
  assert.match(await shown('AACC\tAAAC\tD1\n\nCAAC\tCAAA\tD9\n'), /well 3 was given the reads of D3, with the indices CAAC and CAAA, and its row of the sheet names D9\./);
  // Other indices in the row of a well.
  assert.match(await shown('AACC\tAAAC\tD1\n\nCCAA\tCAAA\tD3\n'), /well 3 was given the reads of D3, with the indices CAAC and CAAA, and its row of the sheet has the indices CCAA and CAAA\./);
  // A sheet with fewer rows than the well has places.
  assert.match(await shown('AACC\tAAAC\tD1\n'), /well 3 was given the reads of D3, with the indices CAAC and CAAA, and the sheet has one row\./);
  // A sheet the program does not take is not shown at all, and the plate says why.
  assert.match(await shown('# plate 7\nAACC\tAAAC\tD1\n'),
    /^The index sheet indices\.tsv is not shown on the plate: line 2 has 1 cell, but the first line names 3 columns\. .+\.$/);
});

test('a sheet that was chosen but not run here adds no well', async () => {
  const found = await table([
    ['well', 'donor', 'gene', 'allele_name', 'count'],
    [1, 'D1', 'G', 'G*01', 9],
    [3, 'someone else', 'G', 'G*01', 9],
    [5, 'D5', 'G', 'G*01', 9],
  ]);
  const { model, notes } = await plateFrom({ found, indices: sheetOf(`${HEADER}AACC\tAAAC\tD1\n\nCAAC\tCAAA\tD3\n\t\tB7\n\t\tD5\nCACA\tCACC\tD6\n`) });
  assert.deepEqual(notes, []);
  // Believed where it names the donor of the well and has its indices; no well for D6.
  assert.deepEqual(laidOut(model).map(([well, , donor, forward, reverse]) => [well, donor, forward ?? null, reverse ?? null]), [
    [1, 'D1', 'AACC', 'AAAC'], [3, 'someone else', null, null], [5, 'D5', null, null]]);
});

test('a well is counted from 1, and written in digits', () => {
  assert.deepEqual(placeOf(1), { plate: 0, row: 0, column: 0, name: 'A1' });
  assert.deepEqual(placeOf(97), { plate: 1, row: 0, column: 0, name: 'A1' });
  for (const none of [0, -5, 1.5, NaN, null, undefined, '3']) assert.equal(placeOf(none), null, String(none));
  assert.deepEqual(['1', '08', '96', '100'].map(wellOf), [1, 8, 96, 100]);
  for (const none of ['0', '-5', '1.5', '1e1', '0x1A', ' ', '', ' 3', 'A1', undefined, null]) assert.equal(wellOf(none), null, String(none));
});

test('a table that names no well for a row lays nothing on a well that does not exist', async () => {
  const model = new PlateModel();
  model.addReadCounts(await table([['well', 'donor', 'count'], [0, 'nobody', 5], ['', 'nobody', 5], [-1, 'nobody', 5], [2, 'D2', 7]]));
  assert.deepEqual([...model.wells.keys()], [2]);
});

// Donor `east` sits in two wells, C7 (well 31) and E7 (well 55). Reads of
// E7 ended up in D7 (well 43), the well of `dee`. `search exact` names a
// well by its donor, and with the well where the donor sits in several.
const KNOWN = [
  ['well', 'donor', 'gene', 'allele_name', 'count', 'ratio', 'allele_few_reads', 'donor_alleles_few_reads', 'donor_spill_log10_ratio', 'donor_possible_spill', 'donor_spill_from', 'donor_spill_alleles', 'spill_from', 'spill_from_count'],
  [31, 'east', 'IGHV1-2', 'IGHV1-2*04', 190, 1, 'false', 0, -0.31, 'false', '', '', '', ''],
  [55, 'east', 'IGHV1-2', 'IGHV1-2*04', 212, 1, 'false', 0, '', 'false', '', '', '', ''],
  [43, 'dee', 'IGHV1-2', 'IGHV1-2*02', 300, 1, 'false', 6, 7.42, 'true', 'east (well 55)', '6', '', ''],
  [43, 'dee', 'IGHV1-2', 'IGHV1-2*04', 40, 0.13, 'true', 6, 7.42, 'true', 'east (well 55)', '6', 'east (well 55)', 212],
  [9, 'north (well 2)', 'IGHV1-2', 'IGHV1-2*02', 250, 1, 'false', 0, -0.2, 'false', '', '', '', ''],
];

test('possible spill-over from a donor that sits in two wells points at the well the program names', async () => {
  const { model } = await plateFrom({ known: await table(KNOWN) });
  assert.deepEqual(model.wellsOf('east').map((well) => well.place.name), ['C7', 'E7']);
  // The arrow comes from E7, the well that is named, not from the first well of the donor.
  const spills = spillOn(model, 0);
  assert.deepEqual(spills.map((spill) => [spill.well.place.name, spill.few, spill.from.map((source) => [source.donor, source.alleles, source.well?.place.name ?? null])]), [
    ['D7', 6, [['east (well 55)', 6, 'E7']]]]);
  // The 40 reads of the reported allele are put down to E7, and nothing to C7.
  assert.deepEqual(model.wells.get(43).took, { reads: 40, alleles: 1 });
  assert.deepEqual(model.wells.get(55).gave, { reads: 40, alleles: 1, into: [{ well: 43, donor: 'dee', reads: 40, alleles: 1 }] });
  assert.equal(model.wells.get(31).gave, undefined);
  const spilled = METRICS.find((metric) => metric.id === 'spill');
  assert.deepEqual([55, 31, 43].map((number) => spilled.value(model.wells.get(number))), [40, null, 0]);
  // How many times likelier with reads of the likeliest other well, also of a well that is not marked.
  assert.deepEqual([43, 31, 55].map((number) => model.wells.get(number).spill.ratio), [7.42, -0.31, null]);
  assert.ok([43, 31, 55].every((number) => model.wells.get(number).spill.older === null));

  // A name is read as the program writes it: a donor by its name, a well
  // of a donor in several wells with its number. A donor whose own name
  // ends that way is that donor.
  assert.deepEqual(model.wellNamed('dee'), { donor: 'dee', well: null });
  assert.deepEqual(model.wellNamed('east (well 55)'), { donor: 'east', well: 55 });
  assert.deepEqual(model.wellNamed('north (well 2)'), { donor: 'north (well 2)', well: null });
  assert.equal(model.wellAt(model.wellNamed('north (well 2)')).place.name, 'A9');
  // A donor without a well, and a donor in two wells that is named without one, cannot be placed.
  assert.equal(model.wellAt(model.wellNamed('nobody')), null);
  assert.equal(model.wellAt({ donor: 'east', well: null }), null);
  // A well that does not hold the donor is not believed.
  assert.deepEqual(model.wellNamed('east (well 43)'), { donor: 'east (well 43)', well: null });
});

test('what a mark rests on keeps the two wells of a donor apart', async () => {
  const rests = await table([
    ['well', 'donor', 'gene', 'allele_name', 'count', 'ratio', 'reads_share', 'reported', 'few_reads_elsewhere', 'other_well', 'other_donor', 'other_count', 'other_reads_share', 'share_times', 'is_spill_from', 'other_foreign_alleles', 'other_foreign_alleles_found', 'other_log10_ratio'],
    [43, 'dee', 'IGHV1-2', 'IGHV1-2*04', 40, 0.1333, 0.05, 'true', 0.0161, 55, 'east', 212, 0.5, 10, 'true', 2, 2, 7.42],
    [43, 'dee', 'IGHV1-2', 'IGHV1-2*04', 40, 0.1333, 0.05, 'true', 0.0161, 31, 'east', 190, 0.45, 9, 'false', 2, 1, 6.5],
    [43, 'dee', 'IGHV1-2', 'IGHV1-2*04', 40, 0.1333, 0.05, 'true', 0.0161, 9, 'north (well 2)', 250, 0.5, 10, 'false', 3, 1, 6.4],
    [43, 'dee', 'IGHV3-7', 'IGHV3-7*03', 6, 0.024, 0.0075, 'false', 0.2, 55, 'east', 180, 0.45, 60, 'true', 2, 2, 7.42],
  ]);
  const { model } = await plateFrom({ known: await table(KNOWN), rests });
  const read = model.wells.get(43).spill.rests;
  assert.deepEqual(read.map((allele) => [allele.allele, allele.others.map((other) => [other.well, other.donor, other.named])]), [
    ['IGHV1-2*04', [[55, 'east', true], [31, 'east', false], [9, 'north (well 2)', false]]],
    ['IGHV3-7*03', [[55, 'east', true]]],
  ]);
  assert.deepEqual(read.map((allele) => allele.elsewhere), [0.0161, 0.2]);
  // E7 carries both alleles and C7 one: they are two wells, not one donor with three.
  const behind = wellsBehind(read);
  assert.deepEqual(behind, [
    { donor: 'east', well: 55, alleles: 2, foreign: 2, found: 2, ratio: 7.42, named: true },
    { donor: 'east', well: 31, alleles: 1, foreign: 2, found: 1, ratio: 6.5, named: false },
    { donor: 'north (well 2)', well: 9, alleles: 1, foreign: 3, found: 1, ratio: 6.4, named: false },
  ]);
  assert.deepEqual(behind.map(keyOf), ['well 55', 'well 31', 'well 9']);
  // C7 is less than ten times less likely than E7, and A9 more.
  assert.deepEqual(nearlyAsLikely(behind).map(keyOf), ['well 31']);
  assert.deepEqual(nearlyAsLikely(behind.slice(1)), [], 'nothing stands beside a well that is not named');
  assert.deepEqual(besideWell(read, 'well 31').map((row) => [row.allele, row.there?.times ?? null]), [['IGHV1-2*04', 9], ['IGHV3-7*03', null]]);
  assert.deepEqual(besideWell(read, 'well 55').map((row) => [row.allele, row.there?.times ?? null]), [['IGHV3-7*03', 60], ['IGHV1-2*04', 10]]);
  // With this table the alleles that are not reported count too: 40 and 6 reads, all put down to E7.
  assert.deepEqual(model.wells.get(43).took, { reads: 46, alleles: 2 });
  assert.equal(model.wells.get(55).gave.reads, 46);
  assert.equal(model.wells.get(31).gave, undefined);
});

test('what is said of a donor without a well stands in each of its wells', async () => {
  const wells = await table([
    ['well', 'donor', 'forward_index', 'reverse_index', 'count'],
    [31, 'east', 'AACC', 'AAAC', 100],
    [43, 'dee', 'ACAC', 'AACA', 70],
    [55, 'east', 'CAAC', 'CAAA', 50],
  ]);
  const genotypes = await table([
    ['donor', 'gene', 'genotype', 'allele_1', 'allele_2'],
    ['east', 'IGHV1-2', 'heterozygous', 'IGHV1-2*02', 'IGHV1-2*04'],
    ['dee', 'IGHV1-2', 'homozygous', 'IGHV1-2*02', ''],
    ['unplaced', 'IGHV1-2', 'homozygous', 'IGHV1-2*02', ''],
  ]);
  const { model } = await plateFrom({ wells, genotypes });
  const genotypeOf = (number) => model.wells.get(number).genotypes.map((entry) => [entry.gene, entry.genotype, entry.alleles]);
  assert.deepEqual(genotypeOf(31), [['IGHV1-2', 'heterozygous', ['IGHV1-2*02', 'IGHV1-2*04']]]);
  assert.deepEqual(genotypeOf(55), genotypeOf(31));
  assert.deepEqual(genotypeOf(43), [['IGHV1-2', 'homozygous', ['IGHV1-2*02']]]);
  // A donor no table has placed gets the first free well.
  assert.equal(model.wells.get(1).donor, 'unplaced');
  // To exclude a donor is to exclude it in all its wells: one donor, two wells, the reads of both.
  assert.deepEqual(donorsOfPlate(model), [{ name: 'east', wells: [31, 55], rows: 150 }, { name: 'dee', wells: [43], rows: 70 }]);
  assert.deepEqual(listOf(await table(KNOWN)).donors, [
    { name: 'north (well 2)', wells: [9], rows: 1 }, { name: 'east', wells: [31, 55], rows: 2 }, { name: 'dee', wells: [43], rows: 2 }]);
});

test('the page says the rule of spill-over with the numbers of the program', async () => {
  const source = async (name) => readFile(new URL(`../../src/columns/spill/${name}.rs`, import.meta.url), 'utf8');
  const number = (rust, name) => Number(rust.match(new RegExp(`pub const ${name}: \\w+ = ([0-9.]+);`))?.[1]);
  const [plate, naming] = [await source('plate'), await source('naming')];
  assert.deepEqual([RULE.reads, RULE.few, RULE.limit], [number(plate, 'MIN_READS'), number(plate, 'FEW'), number(naming, 'LIMIT')]);
  assert.deepEqual([3, 0.5, 1.5, 5, 12, 0.4].map(inWords), ['three', 'half', 'one and a half', 'five', '12', '0.4']);
  assert.match(MEANING.few, /^Alleles with at least three reads and less than half the reads of the main allele/);
  assert.match(MEANING.mark, /came from one other well: at least 10,000 times better than without them/);
  assert.match(METRICS.find((metric) => metric.id === 'few').explain, /at least three reads and less than half the reads/);
});
