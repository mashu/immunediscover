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
import { Screen } from '../js/log.js';
import { STEPS } from '../js/pipeline.js';
import { PlateModel, availableMetrics, isNew, placeOf, totals } from '../js/platemodel.js';
import { choicesOf, commandLine, findCommand, firstSentence, roleOf, typed } from '../js/spec.js';
import { aminoAcidChange, gappedFor, looksGapped, numbering, overlap, readGapped, regionAt, stretches } from '../js/regions.js';
import { readFasta, readTable, sizeOf } from '../js/tables.js';
import { FileSystem, MemoryFile, Wasi } from '../js/wasi.js';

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
  for (const name of ['plate.fastq.gz', 'indices.tsv', 'IGHV.fasta']) {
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
