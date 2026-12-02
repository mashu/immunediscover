// The parts of the web app that do not need a browser: the program
// compiled to WebAssembly on the example plate, and the modules that turn
// forms into command lines and tables into a plate.
//
//   node --test web/test/
//
// Needs web/bin/immunediscover.wasm (scripts/web-app.sh build).

import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import { test } from 'node:test';

import { align, described, withoutFoundSuffix } from '../js/align.js';
import { foundOf, information, likelyLengths, modelOf, shareOf, usual } from '../js/dmodel.js';
import { BUILT_IN, FROM_DATABASE, loadBuiltIn, suggestionFor } from '../js/database.js';
import { groupFiles } from '../js/files.js';
import { alongLoci, placeOf as placeInLocus } from '../js/locus.js';
import { Screen } from '../js/log.js';
import { STEPS, stepById } from '../js/pipeline.js';
import { PlateModel, availableMetrics, isNew, placeOf, totals } from '../js/platemodel.js';
import { choicesOf, commandLine, findCommand, firstSentence, roleOf, typed } from '../js/spec.js';
import { aminoAcidChange, gappedFor, looksGapped, numbering, overlap, readGapped, regionAt, stretches } from '../js/regions.js';
import { blockAt, isBlocked, readIndex } from '../js/bgzf.js';
import { readFasta, readTable, records, rowsFrom, sizeOf } from '../js/tables.js';
import { carriersOf, donorsOf, groupsOf, pairsOf } from '../js/together.js';
import { FileSystem, MemoryFile, Wasi } from '../js/wasi.js';
import { crc32, zipOf } from '../js/zip.js';

const here = new URL('..', import.meta.url);
const module = await WebAssembly.compile(await readFile(new URL('bin/immunediscover.wasm', here)));

/** Run the program on a file system; returns its status and what it wrote. */
async function run(fs, ...args) {
  let out = '';
  let messages = '';
  const decoder = new TextDecoder();
  const wasi = new Wasi({
    args: ['immunediscover', ...args],
    env: { COLUMNS: '96' },
    fs,
    stdout: (bytes) => (out += decoder.decode(bytes)),
    stderr: (bytes) => (messages += decoder.decode(bytes)),
  });
  const instance = await WebAssembly.instantiate(module, wasi.imports(module));
  return { code: wasi.start(instance), out, messages };
}

async function exampleFiles() {
  const fs = new FileSystem();
  for (const name of ['plate.fastq.gz', 'indices.tsv', 'IGHV.fasta', 'IGHD.fasta']) {
    fs.put(name, new MemoryFile(new Uint8Array(await readFile(new URL(`example/${name}`, here)))));
  }
  return fs;
}

const table = (fs, path) => readTable(new Blob([fs.files.get(path).bytes()]));
const spec = JSON.parse((await run(new FileSystem(), 'describe')).out);

test('the program says its version and describes its commands', async () => {
  const version = await run(new FileSystem(), '--version');
  assert.equal(version.code, 0);
  assert.match(version.out, /^immunediscover \d+\.\d+\.\d+ \(Rust\)\n$/);
  assert.equal(spec.program, 'immunediscover');
  assert.ok(findCommand(spec, 'discover alleles'));
  // Every step of the page is a command of the program, and every option
  // and file the page names for it exists.
  for (const step of STEPS) {
    const command = findCommand(spec, step.command);
    assert.ok(command, step.command);
    const ids = new Set(command.arguments.map((a) => a.id));
    const longs = new Set(command.arguments.map((a) => a.long));
    for (const id of [...Object.keys(step.inputs), ...Object.keys(step.results)]) assert.ok(ids.has(id), `${step.command}: ${id}`);
    for (const long of [...step.main, ...(step.leaveOut ?? []), ...Object.keys(step.set ?? {})]) assert.ok(longs.has(long), `${step.command}: --${long}`);
  }
});

test('the example plate goes through every step', async () => {
  const fs = await exampleFiles();
  const demux = await run(fs, 'preprocess', 'demultiplex', 'plate.fastq.gz', 'indices.tsv', 'reads-by-donor.tsv');
  assert.equal(demux.code, 0, demux.messages);
  // Messages are written as for a terminal: with colour and drawn charts.
  assert.match(demux.messages, /\x1b\[/);
  const counts = await table(fs, 'reads-by-donor.tsv.log');
  assert.deepEqual(counts.columns.slice(0, 2), ['well', 'count']);

  const exact = await run(fs, 'search', 'exact', 'reads-by-donor.tsv.gz', 'IGHV.fasta', 'known-alleles.tsv', '--gene', 'V');
  assert.equal(exact.code, 0, exact.messages);
  const found = await run(fs, 'discover', 'alleles', 'reads-by-donor.tsv.gz', 'IGHV.fasta', 'alleles.tsv', '--gene', 'V');
  assert.equal(found.code, 0, found.messages);
  const genotypes = await run(fs, 'analyze', 'haplotype', 'alleles.tsv.gz', 'genotypes.tsv');
  assert.equal(genotypes.code, 0, genotypes.messages);
  // The log of every run is kept in one file.
  const log = new TextDecoder().decode(fs.files.get('immunediscover.log').bytes());
  assert.equal(log.match(/\$ immunediscover /g).length, 4);

  // The two alleles that are not in the database are found, in the
  // donors that carry them.
  const alleles = await table(fs, 'alleles.tsv.gz');
  const name = alleles.columns.indexOf('allele_name');
  const distance = alleles.columns.indexOf('db_distance');
  const novel = new Map();
  for (const row of alleles.rows) {
    if (Number(row[distance]) > 0) novel.set(row[name], (novel.get(row[name]) ?? 0) + 1);
  }
  assert.deepEqual([...novel.values()].sort((a, b) => a - b), [4, 9]);
  assert.ok([...novel.keys()].some((allele) => allele.startsWith('IGHV1-2*01_S')));
  // An allele of the database whose name ends in _S and digits is found
  // in many donors, by both commands, and is not new.
  const named = 'IGHV3-2*01_S4821';
  assert.ok(!novel.has(named));
  assert.ok(alleles.rows.filter((row) => row[name] === named).length > 20);

  // The plate, as the page shows it.
  const model = new PlateModel();
  model.addIndexSheet(await table(fs, 'indices.tsv'));
  model.addReadCounts(counts);
  model.addAlleles('known', await table(fs, 'known-alleles.tsv.gz'));
  model.addAlleles('found', alleles);
  model.addGenotypes(await table(fs, 'genotypes.tsv'));
  assert.equal(model.wells.size, 96);
  assert.equal(model.plates(), 1);
  const plate = totals(model);
  assert.equal(plate.empty, 2);
  assert.deepEqual(plate.low.map((well) => well.well), [30, 67]);
  assert.deepEqual(availableMetrics(model).map((metric) => metric.id), ['reads', 'known', 'new', 'found', 'errors', 'heterozygous']);
  // What is new is what is not in the database, whatever its name:
  // nothing that `search exact` reports, and of the alleles discovery
  // reports only the two that were made up outside the database.
  const all = [...model.wells.values()];
  assert.ok(all.some((well) => (well.known ?? []).some((a) => a.allele === named)));
  assert.ok(all.every((well) => (well.known ?? []).every((a) => !a.isNew)));
  assert.ok(all.every((well) => (well.found ?? []).every((a) => a.allele !== named || !a.isNew)));
  assert.deepEqual(
    [...new Set(all.flatMap((well) => (well.found ?? []).filter((a) => a.isNew).map((a) => a.allele.replace(/_S\d+$/, ''))))].sort(),
    ['IGHV1-2*01', 'IGHV4-1*02'],
  );
  const carriers = [...model.wells.values()].filter((well) => (well.found ?? []).some((a) => a.isNew));
  // Nine donors carry one new allele and four the other; one carries both.
  assert.equal(carriers.length, 12);
  assert.equal(model.wells.get(1).donor, 'donor-01');
  assert.ok(model.wells.get(1).genotypes.length >= 9);
  // The wells that were read less well stand out.
  const errors = (number) => availableMetrics(model).find((m) => m.id === 'errors').value(model.wells.get(number));
  assert.ok(errors(12) > 3 * errors(11), `${errors(12)} against ${errors(11)}`);
});

test('a mistake is answered with the message of the program', async () => {
  const fs = await exampleFiles();
  const wrong = await run(fs, 'search', 'exact', 'indices.tsv', 'IGHV.fasta', 'out.tsv', '--no-log');
  assert.equal(wrong.code, 1);
  assert.match(wrong.messages, /error/);
  assert.ok(!fs.files.has('out.tsv.gz'));
  const usage = await run(fs, 'search', 'exact', '--min-count', 'many');
  assert.equal(usage.code, 2);
});

test('files: written, appended, renamed, listed and removed', async () => {
  const fs = new FileSystem();
  fs.put('a.fasta', new MemoryFile(new TextEncoder().encode('>x*01\nACGT\n')));
  fs.put('b.fasta', new MemoryFile(new TextEncoder().encode('>y*01\nACGA\n')));
  const merged = await run(fs, 'fasta', 'merge', 'folder/all.fasta', 'a.fasta', 'b.fasta', '--no-log');
  // The folder does not exist: the program says so, nothing crashes.
  assert.notEqual(merged.code, null);
  const again = await run(fs, 'fasta', 'merge', 'all.fasta', 'a.fasta', 'b.fasta', '--no-log');
  assert.equal(again.code, 0, again.messages);
  const text = new TextDecoder().decode(fs.files.get('all.fasta').bytes());
  assert.match(text, />x\*01/);
  assert.match(text, />y\*01/);
  assert.deepEqual(fs.entries('').map((entry) => entry.name), ['a.fasta', 'all.fasta', 'b.fasta']);
});

test('a form becomes a command line', () => {
  const command = findCommand(spec, 'discover alleles');
  const by = (long) => command.arguments.find((a) => a.long === long);
  assert.equal(roleOf(command.arguments.find((a) => a.id === 'input')), 'input');
  assert.equal(roleOf(command.arguments.find((a) => a.id === 'output')), 'result');
  assert.equal(roleOf(by('gene')), 'choice');
  assert.deepEqual(choicesOf(by('gene')).map((c) => c.name), ['V', 'D', 'J']);
  assert.equal(roleOf(by('min-count')), 'number');
  assert.equal(roleOf(by('write-unfiltered')), 'switch');
  assert.equal(roleOf(by('pseudogenes')), 'input');

  const empty = commandLine(command, {});
  assert.deepEqual(empty.missing.map((a) => a.value_name), ['READS', 'ALLELES', 'OUTPUT']);
  const { args, missing } = commandLine(command, {
    input: 'reads by donor.tsv.gz', fasta: 'IGHV.fasta', output: 'alleles.tsv',
    [by('gene').id]: 'V', [by('min-count').id]: ' 8 ', [by('min-ratio').id]: '', [by('write-unfiltered').id]: true,
    [by('no-evidence').id]: false,
  });
  assert.equal(missing.length, 0);
  assert.equal(
    typed(args),
    "immunediscover discover alleles 'reads by donor.tsv.gz' IGHV.fasta alleles.tsv --gene V --min-count 8 --write-unfiltered",
  );
  assert.equal(firstSentence('Minimum reads of a sequence.  More\ntext here.'), 'Minimum reads of a sequence.');
});

test('what the program writes becomes lines', () => {
  const screen = new Screen();
  screen.write('Reading\n\x1b[1mwarn');
  screen.write('ing:\x1b[0m low\nAligning 10%\rAligning 55%\rAligned 100%\n\x1b[3');
  screen.write('6m███\x1b[0m 12\n');
  assert.equal(screen.plain(), 'Reading\nwarning: low\nAligned 100%\n███ 12');
  assert.deepEqual(screen.lines[1], [{ text: 'warning:', style: 'bold' }, { text: ' low', style: '' }]);
  assert.deepEqual(screen.lines[3][0], { text: '███', style: 'cyan' });
});

test('a sequence is new when the table says it is not in the database', () => {
  // With the differences from the database: they decide, not the name.
  assert.equal(isNew({ allele_name: 'IGHV1-2*01_S5145', nearest_allele: 'IGHV1-2*01', db_distance: '1' }), true);
  assert.equal(isNew({ allele_name: 'IGHV3-2*01_S4821', nearest_allele: 'IGHV3-2*01_S4821', db_distance: '0' }), false);
  // A table of `search exact`: every row is an allele of the database.
  assert.equal(isNew({ allele_name: 'IGHV3-2*01_S4821' }), false);
  assert.equal(isNew({ allele_name: 'IGHV1-2*01' }), false);
  // Without the column (--no-evidence): named differently from its nearest allele.
  assert.equal(isNew({ allele_name: 'IGHV3-2*01_S0007', nearest_allele: 'IGHV3-2*01_S4821', db_distance: '' }), true);
  assert.equal(isNew({ allele_name: 'IGHV3-2*01_S4821', nearest_allele: 'IGHV3-2*01_S4821', db_distance: '' }), false);
});

test('a new sequence is laid beside an allele and its differences are named', async () => {
  const one = align('ACGTACGTAC', 'ACGTTCGTAC');
  assert.equal(one.distance, 1);
  assert.deepEqual(one.differences.map(described), ['position 5: A to T']);
  assert.equal(one.reference, 'ACGTACGTAC');
  assert.equal(one.other, 'ACGTTCGTAC');
  const longer = align('ACGTACGTAC', 'ACGTAGGGCGTAC');
  assert.equal(longer.reference, 'ACGTA---CGTAC');
  assert.deepEqual(longer.differences.map(described), ['after position 5: GGG (3 bases) added']);
  const shorter = align('ACGTACGTAC', 'ACGTCGTAC');
  assert.equal(shorter.other.length, 10);
  assert.deepEqual(shorter.differences.map((d) => [d.kind, d.from]), [['deletion', 'A']]);
  assert.deepEqual(align('ACGT', 'ACGT').differences, []);
  assert.equal(withoutFoundSuffix('IGHV1-2*01_S5145'), 'IGHV1-2*01');
  assert.equal(withoutFoundSuffix('IGHV1-2*01'), 'IGHV1-2*01');

  // The example: the allele made up one base from IGHV1-2*01 shows that base.
  const database = await readFasta(new Blob([await readFile(new URL('example/IGHV.fasta', here))]));
  assert.equal(database.size, 24);
  const known = database.get('IGHV1-2*01');
  const changed = `${known.slice(0, 151)}${known[151] === 'A' ? 'C' : 'A'}${known.slice(152)}`;
  const found = align(known, changed);
  assert.equal(found.differences.length, 1);
  assert.equal(found.differences[0].position, 152);
});

test('regions come from alleles with IMGT gaps', async () => {
  const text = new TextDecoder().decode(await readFile(new URL('example/IGHV-gapped.fasta', here)));
  assert.ok(looksGapped(text));
  assert.ok(!looksGapped(new TextDecoder().decode(await readFile(new URL('example/IGHV.fasta', here)))));
  const gapped = readGapped(text);
  const database = await readFasta(new Blob([await readFile(new URL('example/IGHV.fasta', here))]));
  assert.equal(gapped.size, database.size);

  // An allele of the file: every base gets its IMGT position.
  const known = database.get('IGHV1-2*01');
  const numbers = numbering(known, gapped.get('IGHV1-2*01'));
  assert.equal(numbers.length, known.length);
  assert.deepEqual(numbers.slice(0, 3), [1, 2, 3]);
  assert.equal(numbers[27], 31, 'after the gap at codon 10');
  assert.deepEqual(stretches(numbers).map((s) => [s.region.name, s.from, s.to]), [
    ['FR1', 1, 75], ['CDR1', 76, 99], ['FR2', 100, 150], ['CDR2', 151, 174], ['FR3', 175, 288], ['CDR3', 289, 296],
  ]);
  // The base changed in the example's new allele lies in CDR2.
  assert.equal(regionAt(numbers[151]).name, 'CDR2');
  const change = aminoAcidChange(known, numbers, 152, known[151] === 'T' ? 'A' : 'T');
  assert.equal(change.codon, Math.ceil(numbers[151] / 3));
  assert.equal(change.bases[0].length, 3);

  // An allele that is not in the file takes the numbering of its gene.
  const source = gappedFor('IGHV1-2*01_S5145', gapped);
  assert.equal(source.name, 'IGHV1-2*01');
  const one = new Map([['IGHV1-2*02', gapped.get('IGHV1-2*02')]]);
  assert.equal(gappedFor('IGHV1-2*01', one).name, 'IGHV1-2*02');
  assert.deepEqual(numbering(known, one.get('IGHV1-2*02')), numbers);
  assert.equal(gappedFor('IGHV9-9*01', gapped), null);
  // A database allele that starts later or ends earlier is numbered where it lies.
  assert.equal(numbering(known.slice(30, 200), gapped.get('IGHV1-2*01'))[0], numbers[30]);
  // A sequence of another gene is not numbered by force.
  assert.equal(numbering(database.get('IGHV5-1*01'), gapped.get('IGHV1-2*01')), null);
  assert.equal(overlap('AAACCCGGG', 'CCCGGGTTT').pairs.length, 6);
  // IMGT headers name the allele in their second field.
  assert.ok(readGapped('>M99641|IGHV1-18*01|Homo sapiens|F|V-REGION\nCAG...GTT\n').has('IGHV1-18*01'));
});

test('wells have their place on the plate', () => {
  assert.deepEqual(placeOf(1), { plate: 0, row: 0, column: 0, name: 'A1' });
  assert.equal(placeOf(12).name, 'A12');
  assert.equal(placeOf(13).name, 'B1');
  assert.equal(placeOf(96).name, 'H12');
  assert.deepEqual(placeOf(97), { plate: 1, row: 0, column: 0, name: 'A1' });
  assert.equal(sizeOf(486748), '475 KB');
});

test('the alleles of the example that are inherited together are found as groups', async () => {
  const fs = await exampleFiles();
  for (const args of [
    ['preprocess', 'demultiplex', 'plate.fastq.gz', 'indices.tsv', 'reads-by-donor.tsv'],
    ['discover', 'alleles', 'reads-by-donor.tsv.gz', 'IGHV.fasta', 'alleles.tsv', '--gene', 'V'],
    ['analyze', 'cooccurrence', 'alleles.tsv.gz', 'pairs.tsv'],
  ]) {
    const done = await run(fs, ...args);
    assert.equal(done.code, 0, done.messages);
  }
  const result = await table(fs, 'pairs.tsv');
  assert.deepEqual(result.columns, ['allele_a', 'allele_b', 'donors_a', 'donors_b', 'support', 'expected', 'rho', 'jaccard', 'p_value', 'q_value']);
  const pairs = pairsOf(result);
  const carriers = carriersOf(await table(fs, 'alleles.tsv.gz'));
  assert.equal(carriers.donors.size, 92);
  assert.equal(carriers.fresh.size, 2);

  // Four neighbouring genes come in two versions of the chromosome, and
  // the new allele of IGHV1-2 lies beside one allele of IGHV3-3.
  const groups = groupsOf(pairs, { atLeast: 0.5, notByChance: true });
  assert.deepEqual(groups.map((group) => group.alleles), [
    ['IGHV1-1*02', 'IGHV2-1*02', 'IGHV3-2*01_S4821', 'IGHV4-2*02'],
    ['IGHV1-1*01', 'IGHV2-1*01', 'IGHV3-2*01', 'IGHV4-2*01'],
    ['IGHV1-2*01_S5145', 'IGHV3-3*02'],
  ]);
  assert.ok(groups[0].strength > 0.8 && groups[0].strength > groups[1].strength);
  // Every pair of the first group holds by itself.
  assert.equal(groups[0].links.length, 6);
  assert.equal(groups[0].pairs.length, 6);
  // All nine carriers of the new allele carry its neighbour.
  const beside = donorsOf(groups[2], carriers);
  assert.equal(beside.all, 9);
  assert.ok(beside.some > 0 && beside.rows[0].carried.size === 2);
  // Nothing goes together perfectly here, and without the test against
  // chance weaker pairs join.
  assert.equal(groupsOf(pairs, { atLeast: 1, notByChance: true }).length, 0);
  assert.ok(groupsOf(pairs, { atLeast: 0.2, notByChance: false }).flatMap((group) => group.alleles).length >= 10);

  // The genes of the example, as their names place them.
  const laid = alongLoci([...carriers.of.keys()].map((allele) => allele.split('*')[0]));
  assert.equal(laid.length, 1);
  assert.deepEqual(laid[0].genes.map((entry) => entry.gene), ['IGHV3-3', 'IGHV1-2', 'IGHV3-2', 'IGHV4-2', 'IGHV1-1', 'IGHV2-1', 'IGHV3-1', 'IGHV4-1', 'IGHV5-1', 'IGHV6-1']);
});

test('groups are the alleles joined by pairs that hold', () => {
  const pair = (a, b, rho, q) => ({ a, b, rho, q, donorsA: 5, donorsB: 5, both: 4, expected: 1, p: q });
  const pairs = [pair('A*01', 'B*01', 0.9, 0.001), pair('B*01', 'C*01', 0.6, 0.01), pair('A*01', 'C*01', 0.3, 0.2), pair('D*01', 'E*01', 0.95, 0.4), pair('A*01', 'D*01', -0.2, 1)];
  const strict = groupsOf(pairs, { atLeast: 0.5, notByChance: true });
  // A chain: A with B, B with C; A and C only by way of B.
  assert.deepEqual(strict.map((group) => group.alleles), [['A*01', 'B*01', 'C*01']]);
  assert.equal(strict[0].links.length, 2);
  assert.equal(strict[0].pairs.length, 3);
  assert.ok(Math.abs(strict[0].strength - 0.6) < 1e-12);
  // D and E go together strongly, but chance explains it.
  const loose = groupsOf(pairs, { atLeast: 0.5, notByChance: false });
  assert.deepEqual(loose.map((group) => group.alleles), [['D*01', 'E*01'], ['A*01', 'B*01', 'C*01']]);
  assert.deepEqual(groupsOf(pairs, { atLeast: 0.7, notByChance: true }).map((group) => group.alleles), [['A*01', 'B*01']]);
  assert.deepEqual(groupsOf([], { atLeast: 0.5, notByChance: true }), []);
});

test('genes are placed along their locus by their names', () => {
  const order = (...genes) => alongLoci(genes).flatMap((locus) => locus.genes.map((entry) => entry.gene));
  // Heavy chain V genes count from the D genes outwards; a gene named
  // after a neighbour lies beside it; D and J genes follow in their order.
  assert.deepEqual(
    order('IGHJ4', 'IGHV6-1', 'IGHD3-10', 'IGHV3-30', 'IGHV1-69', 'IGHV3-30-3', 'IGHV1-69D', 'IGHD1-1', 'IGHV1-2', 'IGHJ6', 'IGHV3-23'),
    ['IGHV1-69D', 'IGHV1-69', 'IGHV3-30-3', 'IGHV3-30', 'IGHV3-23', 'IGHV1-2', 'IGHV6-1', 'IGHD1-1', 'IGHD3-10', 'IGHJ4', 'IGHJ6'],
  );
  // The two genes whose number misleads lie where they were found.
  assert.deepEqual(order('IGHV3-11', 'IGHV3-64D', 'IGHV5-10-1', 'IGHV3-7', 'IGHV4-39', 'IGHV3-43D', 'IGHV4-38-2', 'IGHV3-38'),
    ['IGHV4-39', 'IGHV3-43D', 'IGHV4-38-2', 'IGHV3-38', 'IGHV3-11', 'IGHV3-64D', 'IGHV5-10-1', 'IGHV3-7']);
  // The far kappa genes mirror the near ones.
  assert.deepEqual(order('IGKV4-1', 'IGKV1D-39', 'IGKV1-39', 'IGKV3D-7', 'IGKJ2'), ['IGKV3D-7', 'IGKV1D-39', 'IGKV1-39', 'IGKV4-1', 'IGKJ2']);
  // T cell receptor genes are numbered along the locus.
  assert.deepEqual(order('TRBV7-2', 'TRBJ2-1', 'TRBV20-1', 'TRBV7-9', 'TRBD1', 'TRBV2'), ['TRBV2', 'TRBV7-2', 'TRBV7-9', 'TRBV20-1', 'TRBD1', 'TRBJ2-1']);
  // Every locus by itself; names that tell no place come last.
  const laid = alongLoci(['IGLV3-21', 'IGHV3-NL1', 'IGHV1-2', 'IGHV1/OR15-1', 'IGLV2-14']);
  assert.deepEqual(laid.map((locus) => [locus.locus, locus.genes.map((entry) => entry.gene)]), [
    ['IGH', ['IGHV1-2']],
    ['IGL', ['IGLV3-21', 'IGLV2-14']],
    [null, ['IGHV1/OR15-1', 'IGHV3-NL1']],
  ]);
  assert.equal(placeInLocus('IGHV1-2*02_S1234').locus, 'IGH');
  assert.equal(placeInLocus('control'), null);
});

test('files are listed by where they come from', () => {
  const commands = { demultiplex: 'preprocess demultiplex', alleles: 'discover alleles', exact: 'search exact' };
  const of = { commandOf: (from) => commands[from] ?? from.slice(4), nameOf: (from) => ({ demultiplex: 'Split reads into donors', alleles: 'Find new alleles', exact: 'Count known alleles' })[from] ?? from.slice(4) };
  const files = [
    { path: 'plate.fastq.gz', from: 'you', added: 1 },
    { path: 'IGHV.fasta', from: 'example', added: 2 },
    { path: 'reads-by-donor.tsv.gz', from: 'demultiplex', added: 3 },
    { path: 'reads-by-donor.tsv.log', from: 'demultiplex', added: 4 },
    { path: 'immunediscover.log', from: 'log', added: 9 },
    { path: 'alleles.tsv.gz', from: 'alleles', added: 6 },
    { path: 'known-alleles.tsv.gz', from: 'exact', added: 5 },
    { path: 'merged.fastq.gz', from: 'cmd:preprocess merge-pairs', added: 7 },
    { path: 'nearest.tsv.gz', from: 'cmd:search nearest', added: 8 },
  ];
  const groups = groupFiles(files, of);
  assert.deepEqual(groups.map((group) => [group.id, group.parts.map((part) => [part.title, part.files.map((file) => file.path)])]), [
    ['added', [[null, ['plate.fastq.gz', 'IGHV.fasta']]]],
    ['prepared', [['Split reads into donors', ['reads-by-donor.tsv.gz', 'reads-by-donor.tsv.log']], ['preprocess merge-pairs', ['merged.fastq.gz']]]],
    ['results', [['Count known alleles', ['known-alleles.tsv.gz']], ['Find new alleles', ['alleles.tsv.gz']], ['search nearest', ['nearest.tsv.gz']]]],
    ['log', [[null, ['immunediscover.log']]]],
  ]);
  // Groups without files are left out.
  assert.deepEqual(groupFiles(files.slice(0, 2), of).map((group) => group.id), ['added']);
  assert.deepEqual(groupFiles([], of), []);
});

test('several files become one .zip', async () => {
  assert.equal(await crc32(new Blob(['hello'])), 0x3610a686);
  assert.equal(await crc32(new Blob([])), 0);
  const files = [{ name: 'alleles.tsv', blob: new Blob(['case\tallele_name\n']) }, { name: 'läufe/pairs.tsv', blob: new Blob(['hello']) }];
  const zip = new Uint8Array(await (await zipOf(files, new Date(2026, 11, 1, 16, 30, 10))).arrayBuffer());
  const view = new DataView(zip.buffer);
  const text = (from, length) => new TextDecoder().decode(zip.subarray(from, from + length));
  // The first file: its header, its name, its bytes as they are.
  assert.equal(view.getUint32(0, true), 0x04034b50);
  assert.equal(view.getUint16(8, true), 0, 'stored, not compressed');
  assert.equal(view.getUint32(18, true), 17);
  assert.equal(text(30, 11), 'alleles.tsv');
  assert.equal(text(41, 17), 'case\tallele_name\n');
  // The end: two files, and where their list starts.
  const end = zip.length - 22;
  assert.equal(view.getUint32(end, true), 0x06054b50);
  assert.equal(view.getUint16(end + 10, true), 2);
  const list = view.getUint32(end + 16, true);
  assert.equal(view.getUint32(list, true), 0x02014b50);
  // The second entry of the list names the second file and its checksum.
  const second = list + 46 + 11;
  assert.equal(view.getUint32(second + 16, true), 0x3610a686);
  assert.equal(view.getUint32(second + 42, true), 30 + 11 + 17, 'where the second file starts');
  assert.equal(text(second + 46, 16), 'läufe/pairs.tsv');
  assert.equal(list + view.getUint32(end + 12, true), end);
});

test('the model of D genes is written, read and finds the D gene that is not in the database', async () => {
  const fs = await exampleFiles();
  for (const args of [
    ['preprocess', 'demultiplex', 'plate.fastq.gz', 'indices.tsv', 'reads-by-donor.tsv'],
    ['discover', 'dgenes', 'reads-by-donor.tsv.gz', 'IGHD.fasta', 'd-genes.tsv'],
  ]) {
    const done = await run(fs, ...args);
    assert.equal(done.code, 0, done.messages);
  }
  const written = await table(fs, 'd-genes.tsv.model.tsv');
  assert.deepEqual(written.columns, ['part', 'position', 'A', 'C', 'G', 'T', 'probability', 'examples']);
  const model = modelOf(written);
  assert.ok(model.examples > 100);
  assert.deepEqual([...model.signals].map(([part, positions]) => [part, positions.length]), [
    ['pre_nonamer', 9], ['pre_spacer', 12], ['pre_heptamer', 7], ['post_heptamer', 7], ['post_spacer', 12], ['post_nonamer', 9],
  ]);
  // Every position is a set of shares; the gene has its own.
  for (const positions of model.signals.values()) for (const shares of positions) assert.ok(Math.abs(shares.reduce((a, b) => a + b) - 1) < 1e-9);
  assert.ok(Math.abs(model.gene.reduce((a, b) => a + b) - 1) < 1e-9);
  assert.ok(Math.abs(model.lengths.reduce((sum, entry) => sum + entry.probability, 0) - 1) < 1e-9);
  // The signals of the example are near the usual ones; the three bases
  // of a heptamer next to the gene never change.
  assert.equal(usual(model.signals.get('pre_heptamer')), 'CACTGTG');
  assert.equal(usual(model.signals.get('post_heptamer')), 'CACAGTG');
  assert.ok(shareOf(model, 'pre_heptamer', 6, 'G') > 0.99);
  assert.ok(shareOf(model, 'post_heptamer', 0, 'C') > 0.99);
  assert.ok(information(model.signals.get('post_heptamer')[0]) > 1.9);
  assert.equal(shareOf(model, 'pre_heptamer', 0, 'N'), null);
  assert.deepEqual(likelyLengths(model.lengths), { from: 17, to: 31 });
  assert.equal(information([0.25, 0.25, 0.25, 0.25]), 0);
  assert.equal(information([1, 0, 0, 0]), 2);
  assert.equal(modelOf({ columns: [], rows: [] }), null);

  // The known D alleles are found, and one sequence that is not among
  // them, with the usual heptamers on both sides.
  const found = foundOf(await table(fs, 'd-genes.tsv.gz'));
  const fresh = found.filter((entry) => entry.isNew);
  assert.equal(fresh.length, 1);
  assert.equal(found[0], fresh[0]);
  assert.ok(fresh[0].donors >= 9 && fresh[0].donors <= 11, String(fresh[0].donors));
  assert.equal(fresh[0].sequence.length, 23);
  assert.equal(fresh[0].flanks.pre_heptamer, 'CACTGTG');
  assert.equal(fresh[0].flanks.post_heptamer, 'CACAGTG');
  assert.ok(fresh[0].confidence > 0.9);
  assert.equal(found.length - 1, 15);
  assert.ok(found.slice(1).every((entry) => entry.distance === 0 && entry.name.startsWith('IGHD')));
});

test('reads with one error are counted with their sequence when asked, and nothing is lost', async () => {
  const fs = await exampleFiles();
  for (const args of [
    ['preprocess', 'demultiplex', 'plate.fastq.gz', 'indices.tsv', 'reads-by-donor.tsv'],
    ['discover', 'alleles', 'reads-by-donor.tsv.gz', 'IGHV.fasta', 'alleles.tsv', '--gene', 'V'],
    ['discover', 'alleles', 'reads-by-donor.tsv.gz', 'IGHV.fasta', 'with-errors.tsv', '--gene', 'V', '--absorb-errors'],
  ]) {
    const done = await run(fs, ...args);
    assert.equal(done.code, 0, done.messages);
  }
  const plain = await table(fs, 'alleles.tsv.gz');
  const boosted = await table(fs, 'with-errors.tsv.gz');
  assert.ok(!plain.columns.includes('absorbed'));
  assert.ok(boosted.columns.includes('absorbed') && boosted.columns.includes('satellites'));
  const byKey = (read) => new Map(records(read, ['case', 'allele_name', 'count', 'absorbed', 'db_distance']).map((row) => [`${row.case} ${row.allele_name}`, row]));
  const [before, after] = [byKey(plain), byKey(boosted)];
  // Everything reported without the option is reported with it, with at
  // least as many reads; and some alleles of donors with few reads are new.
  for (const [key, row] of before) {
    assert.ok(after.has(key), key);
    assert.ok(Number(after.get(key).count) >= Number(row.count), key);
    assert.equal(Number(after.get(key).count) - Number(after.get(key).absorbed), Number(row.count), key);
  }
  assert.ok(after.size > before.size);
  const gained = [...after].filter(([key]) => !before.has(key)).map(([, row]) => row);
  assert.ok(gained.every((row) => Number(row.absorbed) > 0 && Number(row.count) >= 5));
  // The two sequences outside the database are in the same donors.
  const fresh = (rows) => [...rows.values()].filter((row) => Number(row.db_distance) > 0).length;
  assert.equal(fresh(after), fresh(before));
  // What was taken in is listed: single reads, each one difference from its sequence.
  const taken = records(await table(fs, 'with-errors.absorbed.tsv.gz'), ['sequence_with_flanks', 'read_sequence', 'reads', 'change', 'position']);
  assert.ok(taken.length > 1000);
  assert.ok(taken.every((row) => row.reads === '1' && /^[ACGT]>[ACGT]$/.test(row.change)));
  const differences = (a, b) => [...a].filter((base, at) => base !== b[at]).length;
  assert.ok(taken.slice(0, 50).every((row) => differences(row.sequence_with_flanks, row.read_sequence) === 1));
});

test('the table of reads is blocked gzip with an index, and any part of it can be read', async () => {
  const fs = await exampleFiles();
  const done = await run(fs, 'preprocess', 'demultiplex', 'plate.fastq.gz', 'indices.tsv', 'reads-by-donor.tsv');
  assert.equal(done.code, 0, done.messages);
  const file = fs.files.get('reads-by-donor.tsv.gz').bytes();
  const blob = new Blob([file]);
  assert.ok(isBlocked(file));
  // Read as a whole by the page, and by an ordinary reader of gzip.
  const whole = await readTable(blob);
  assert.deepEqual(whole.columns, ['well', 'case', 'name', 'genomic_sequence', 'expected_errors']);
  assert.ok(whole.rows.length > 40000);
  const { gunzipSync } = await import('node:zlib');
  const text = new TextDecoder().decode(gunzipSync(file));
  assert.equal(text.split('\n').length - 2, whole.rows.length);
  // The index says where every block starts.
  const starts = readIndex(fs.files.get('reads-by-donor.tsv.gz.gzi').bytes().slice().buffer);
  assert.ok(starts.length > 100);
  assert.deepEqual(starts[0], { inFile: 0, inText: 0 });
  assert.ok(starts.every((start, i) => i === 0 || (start.inFile > starts[i - 1].inFile && start.inText === starts[i - 1].inText + 0xff00)));
  assert.equal(blockAt(starts, 0xff00 - 1), starts[0]);
  assert.equal(blockAt(starts, 0xff00), starts[1]);
  // Rows from the middle and from near the end are the rows that stand there.
  const lines = text.split('\n');
  for (const share of [0.37, 0.5, 0.999]) {
    const place = Math.floor(share * text.length);
    const rows = await rowsFrom(blob, starts, place, 5);
    const first = text.slice(0, place).split('\n').length;
    assert.ok(rows.length > 0);
    assert.deepEqual(rows.map((row) => row.join('\t')), lines.slice(first, first + rows.length), String(share));
  }
});

test('a step is given the alleles of the page unless you add your own', () => {
  const v = stepById('alleles').inputs.fasta;
  const d = stepById('dgenes').inputs.fasta;
  const builtIn = BUILT_IN.files.map((file, i) => ({ path: file.path, from: FROM_DATABASE, added: i + 1 }));
  // Nothing added: the built-in alleles of the genes the step works on.
  assert.equal(suggestionFor(v, builtIn).path, 'KIARVA-human-IGHV.fasta');
  assert.equal(suggestionFor(d, builtIn).path, 'KIARVA-human-IGHD.fasta');
  // A file of your own comes first, by its name or as the only FASTA.
  const withOwn = (...paths) => [...paths.map((path, i) => ({ path, from: 'you', added: 10 + i })), ...builtIn];
  assert.equal(suggestionFor(v, withOwn('IGKV.fasta')).path, 'IGKV.fasta');
  assert.equal(suggestionFor(v, withOwn('my-database.fa')).path, 'my-database.fa');
  assert.equal(suggestionFor(d, withOwn('TRBD.fasta')).path, 'TRBD.fasta');
  // Your D or J alleles are not taken for V alleles: there the page keeps its own.
  assert.equal(suggestionFor(v, withOwn('IGHD.fasta', 'IGHJ.fasta')).path, 'KIARVA-human-IGHV.fasta');
  assert.equal(suggestionFor(d, withOwn('IGHV.fasta')).path, 'KIARVA-human-IGHD.fasta');
  // What a step made is no database, and without any file there is nothing to suggest.
  assert.equal(suggestionFor(v, [{ path: 'new-alleles.fasta', from: 'alleles', added: 20 }]), null);
  assert.equal(suggestionFor(v, []), null);
});

test('the alleles of the page are fetched from its folder, and a missing file is left out', async () => {
  const asked = [];
  const get = async (address) => {
    asked.push(address);
    return address.endsWith('IGHD.fasta') ? { ok: false } : { ok: true, blob: async () => new Blob(['>a\nACGT\n']) };
  };
  const files = await loadBuiltIn(get);
  assert.deepEqual(asked, ['db/kiarva/IGHV.fasta', 'db/kiarva/IGHD.fasta', 'db/kiarva/IGHJ.fasta']);
  assert.deepEqual(files.map((file) => file.path), ['KIARVA-human-IGHV.fasta', 'KIARVA-human-IGHJ.fasta']);
});

test('the alleles of the page are a group of their own in the list of files', () => {
  const of = { commandOf: () => 'search exact', nameOf: () => 'Count known alleles' };
  const files = [
    { path: 'plate.fastq.gz', from: 'you', added: 3 },
    { path: 'KIARVA-human-IGHV.fasta', from: FROM_DATABASE, added: 1 },
    { path: 'KIARVA-human-IGHD.fasta', from: FROM_DATABASE, added: 2 },
  ];
  const groups = groupFiles(files, of);
  assert.deepEqual(groups.map((group) => group.id), ['added', 'database']);
  assert.deepEqual(groups[1].parts[0].files.map((file) => file.path), ['KIARVA-human-IGHV.fasta', 'KIARVA-human-IGHD.fasta']);
});
