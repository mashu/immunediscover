// What the page says of the places `search genome` found.
//
//   node --test web/test/

import assert from 'node:assert/strict';
import { test } from 'node:test';

import { differencesInWords, isAsNearElsewhere, isUnchanged, sequencesOf } from '../js/genomeplaces.js';
import { readTable } from '../js/tables.js';

/** The table of a sequence of 296 bases, with the cells of `places`. */
const table = (columns, places) => readTable(new Blob([[
  ['allele_name', 'genome_record', 'genome_chromosome', 'genome_other_position', ...columns],
  ...places.map((cells, at) => [`IGHV1-1*01_S${at}`, 'chr14', '14', 'chr15:1001', ...cells]),
].map((line) => `${line.join('\t')}\n`).join('')]));
const COLUMNS = ['genome_distance', 'genome_unread', 'genome_cigar', 'genome_other_distance', 'genome_other_unread'];

test('a place with bases that were not read does not hold a sequence unchanged', async () => {
  const [whole, partly, other] = sequencesOf(await table(COLUMNS, [
    [0, 0, '296=', 4, 0],
    [0, 5, '100=5M191=', 1, 0],
    [2, 1, '100=2X1M193=', 9, 0],
  ]));
  assert.deepEqual([whole, partly, other].map(isUnchanged), [true, false, false]);
  assert.deepEqual([whole, partly, other].map(differencesInWords), ['0 differences', '0 differences, 5 bases not read', '2 differences, 1 base not read']);
});

test('two places are as near when the same share of the bases that were read differs', async () => {
  const sequences = sequencesOf(await table(COLUMNS, [
    // As many differences, and every base read.
    [2, 0, '100=2X194=', 2, 0],
    // As many differences, of fewer bases that were read elsewhere.
    [2, 0, '100=2X194=', 2, 49],
    // Half of the bases read there, and half as many differences.
    [2, 0, '100=2X194=', 1, 148],
    // No difference among those that were read, here or there.
    [0, 0, '296=', 0, 7],
    // An added base is one of the sequence, a missing one is not.
    [2, 0, '100=1I195=1D', 1, 148],
    [3, 0, '296=', 4, 0],
  ]));
  assert.deepEqual(sequences.map((sequence) => sequence.length), [296, 296, 296, 296, 296, 296]);
  assert.deepEqual(sequences.map(isAsNearElsewhere), [true, false, true, true, true, false]);
  assert.equal(isAsNearElsewhere({ length: 296, distance: 2, unread: 0, other: null }), false);
});

test('a table of an earlier version tells the bases that were not read by the alignment', async () => {
  const [sequence] = sequencesOf(await table(['genome_distance', 'genome_cigar', 'genome_other_distance'], [[0, '100=5M191=', 0]]));
  assert.equal(sequence.unread, 5);
  assert.equal(isUnchanged(sequence), false);
  assert.equal(isAsNearElsewhere(sequence), true);
});

test('a sequence without a place is neither unchanged nor near elsewhere', async () => {
  const [sequence] = sequencesOf(await readTable(new Blob(['allele_name\tgenome_record\tgenome_distance\tgenome_unread\tgenome_cigar\nIGHV1-1*01_S1\t\t\t\t\n'])));
  assert.equal(sequence.record, null);
  assert.equal(isUnchanged(sequence), false);
  assert.equal(isAsNearElsewhere(sequence), false);
});
