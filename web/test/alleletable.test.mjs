// Tables of sequences with several rows for one sequence of one donor:
// who counts sequences or donors counts each once.
//
//   node --test web/test/

import assert from 'node:assert/strict';
import { test } from 'node:test';

import { onePerDonor, onePerWell } from '../js/alleletable.js';
import { foundOf, knownLengths, modelOf, usual } from '../js/dmodel.js';
import { PlateModel } from '../js/platemodel.js';
import { heterozygousShare } from '../js/results.js';

/** A table as `readTable` gives it, from records. */
const tableOf = (rows) => {
  const columns = Object.keys(rows[0]);
  return { columns, rows: rows.map((row) => columns.map((column) => row[column])) };
};

// Donor D1 sits in wells 1 and 2, D2 in well 3. The sequence S has two
// versions of the bases beside it in well 1; each row has all its reads.
const ROWS = [
  { well: '1', donor: 'D1', allele_name: 'S', flank_index: '2', count: '40', absorbed_reads: '3' },
  { well: '1', donor: 'D1', allele_name: 'S', flank_index: '1', count: '40', absorbed_reads: '3' },
  { well: '2', donor: 'D1', allele_name: 'S', flank_index: '1', count: '60', absorbed_reads: '1' },
  { well: '3', donor: 'D2', allele_name: 'S', flank_index: '1', count: '10', absorbed_reads: '0' },
  { well: '3', donor: 'D2', allele_name: 'T', flank_index: '1', count: '20', absorbed_reads: '0' },
];

test('a sequence with several versions of its flanks counts once in a well', () => {
  assert.deepEqual(onePerWell(ROWS).map((row) => [row.well, row.allele_name, row.flank_index]), [
    ['1', 'S', '1'], ['2', 'S', '1'], ['3', 'S', '1'], ['3', 'T', '1'],
  ]);
});

test('a donor in two wells counts once, with the reads of both', () => {
  assert.deepEqual(onePerDonor(ROWS).map((row) => [row.donor, row.allele_name, row.well, row.count, row.absorbed_reads]), [
    ['D1', 'S', '2', '100', '4'], ['D2', 'S', '3', '10', '0'], ['D2', 'T', '3', '20', '0'],
  ]);
  // A table without these columns has one row for each already.
  const plain = [{ donor: 'D1', allele_name: 'S', count: '5' }, { donor: 'D1', allele_name: 'T', count: '6' }];
  assert.deepEqual(onePerDonor(plain), plain);
});

test('the donors of a D sequence are counted, not its rows', () => {
  const rows = ROWS.map((row) => ({ ...row, nearest_allele: 'S', db_distance: row.allele_name === 'S' ? '0' : '9', sequence: row.allele_name, signal_log_odds: '10' }));
  const found = foundOf(tableOf(rows));
  assert.deepEqual(found.map((entry) => [entry.name, entry.donors, entry.perDonor.map((donor) => donor.value)]), [['T', 1, [20]], ['S', 2, [100, 10]]]);
});

test('the plate counts a sequence of a well once, and says of a donor whose well no table names that it is not known', () => {
  const model = new PlateModel();
  const rows = ROWS.map((row) => ({ ...row, gene: row.allele_name, nearest_allele: row.allele_name, db_distance: '0' }));
  model.addAlleles('found', tableOf(rows));
  assert.equal(model.wells.get(1).found.length, 1);
  assert.deepEqual([...model.wells.values()].map((well) => well.isPlaced), [true, true, true]);

  // A donor known from its genotypes alone is drawn in a free place, which is not its well.
  model.addGenotypes(tableOf([{ donor: 'D9', gene: 'S', genotype: 'homozygous', allele_1: 'S', allele_2: '' }]));
  assert.deepEqual([...model.wells.values()].map((well) => [well.donor, well.isPlaced]), [['D1', true], ['D1', true], ['D2', true], ['D9', false]]);
});

test('a model with spacers of 12 and 23 bases is read, and its lengths are those of the known genes', () => {
  const [A, C, G, T] = ['0.1', '0.7', '0.1', '0.1'];
  const part = (name, length) => Array.from({ length }, (_, at) => ({ part: name, position: String(at + 1), A, C, G, T, probability: '', examples: '2' }));
  const lengths = [[10, 0.02], [11, 0.02], [12, 0.45], [13, 0.02], [14, 0.02], [15, 0.02], [16, 0.45]];
  const table = tableOf([
    ...part('pre_nonamer', 9), ...part('pre_spacer', 12), ...part('pre_heptamer', 7), ...part('gene', 1),
    ...part('post_heptamer', 7), ...part('post_spacer', 23), ...part('post_nonamer', 9),
    ...lengths.map(([length, probability]) => ({ part: 'gene_length', position: String(length), A: '', C: '', G: '', T: '', probability: String(probability), examples: '2' })),
  ]);
  const model = modelOf(table);
  assert.equal(model.signals.get('post_spacer').length, 23);
  assert.equal(usual(model.signals.get('post_nonamer')), 'CCCCCCCCC');
  const { from, to, entries } = knownLengths(model.lengths);
  assert.deepEqual([from, to, entries.length], [12, 16, 5]);
  // Genes of one length only, and a model that tried no other.
  assert.deepEqual(knownLengths([{ length: 12, probability: 1 }]), { entries: [{ length: 12, probability: 1 }], from: 12, to: 12 });
  assert.equal(knownLengths([]), null);
});

test('the share of heterozygous genes is taken of all pairs, also of those that cannot be told', () => {
  // Of 20 pairs 8 are seen to be heterozygous. Of the 10 that were told it would be 80 %.
  const counts = new Map([['heterozygous', 8], ['homozygous', 2], ['undecided', 10]]);
  assert.deepEqual(heterozygousShare(counts), { share: '40% or more', of: 'of all donor and gene pairs, the undecided among them' });
  assert.deepEqual(heterozygousShare(new Map([['heterozygous', 1], ['homozygous', 3]])), { share: '25%', of: 'of all donor and gene pairs' });
});
