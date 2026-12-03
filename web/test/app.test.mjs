// The parts of the web app that do not need a browser: the program
// compiled to WebAssembly on the example plate, and the modules that turn
// forms into command lines and tables into a plate.
//
//   node --test web/test/
//
// Needs web/bin/immunediscover.wasm (scripts/web-app.sh build).

import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { readFile } from 'node:fs/promises';
import { test } from 'node:test';

import { align, described, withoutFoundSuffix } from '../js/align.js';
import { DECIDED, between, joinOf, joinsOf, readsOf, storyOf, verdictOf } from '../js/joinoftwo.js';
import { besideKnown, foundOf, information, likelyLengths, modelOf, shareOf, signalDifferences, usual } from '../js/dmodel.js';
import { FROM_DATABASE, FROM_GENOMES, GENOMES, REMOTE, genomeFiles, genomeLabel, isBuiltIn, isGenome, loadBuiltIn, pathOf, suggestionFor } from '../js/database.js';
import { groupFiles } from '../js/files.js';
import { alongLoci, placeOf as placeInLocus } from '../js/locus.js';
import { Screen } from '../js/log.js';
import { STEPS, stepById } from '../js/pipeline.js';
import { MUCH_MORE, designOf, indexDistance, spreadOf, tieOf } from '../js/onplate.js';
import { PlateModel, SHEET_COLUMNS, availableMetrics, isNew, placeOf, sheetTemplate, totals } from '../js/platemodel.js';
import { choicesOf, commandLine, findCommand, firstSentence, roleOf, typed } from '../js/spec.js';
import { CHAINS, aminoAcidChange, anchorsOf, chainOf, regionAt, regionsFor, regionsOf, translate } from '../js/regions.js';
import { blockAt, isBlocked, readIndex } from '../js/bgzf.js';
import { readFasta, readTable, records, rowsFrom, sizeOf } from '../js/tables.js';
import { arrayIndexOf } from '../js/results.js';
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

/** The example plate, with the alleles that come with the page as its known alleles. */
async function exampleFiles() {
  const fs = new FileSystem();
  for (const name of ['example/plate.fastq.gz', 'example/indices.tsv', 'db/kiarva/IGHV.fasta', 'db/kiarva/IGHD.fasta']) {
    fs.put(name.split('/').pop(), new MemoryFile(new Uint8Array(await readFile(new URL(name, here)))));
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
  assert.deepEqual(counts.columns, ['well', 'case', 'forward_index', 'reverse_index', 'count', 'mean_length', 'std_length']);

  const exact = await run(fs, 'search', 'exact', 'reads-by-donor.tsv.gz', 'IGHV.fasta', 'known-alleles.tsv', '--gene', 'V');
  assert.equal(exact.code, 0, exact.messages);
  const found = await run(fs, 'discover', 'alleles', 'reads-by-donor.tsv.gz', 'IGHV.fasta', 'alleles.tsv', '--gene', 'V');
  assert.equal(found.code, 0, found.messages);
  const genotypes = await run(fs, 'analyze', 'genotype', 'alleles.tsv.gz', 'genotypes.tsv');
  assert.equal(genotypes.code, 0, genotypes.messages);
  // The log of every run is kept in one file.
  const log = new TextDecoder().decode(fs.files.get('immunediscover.log').bytes());
  assert.equal(log.match(/\$ immunediscover /g).length, 4);

  // The two alleles that are not in KIARVA are found, in the donors
  // that carry them.
  const alleles = await table(fs, 'alleles.tsv.gz');
  const name = alleles.columns.indexOf('allele_name');
  const distance = alleles.columns.indexOf('db_distance');
  const novel = new Map();
  for (const row of alleles.rows) {
    if (Number(row[distance]) > 0) novel.set(row[name], (novel.get(row[name]) ?? 0) + 1);
  }
  assert.deepEqual([...novel.values()].sort((a, b) => a - b), [4, 9]);
  assert.ok([...novel.keys()].some((allele) => allele.startsWith('IGHV1-2*02_S')));
  // An allele of the database whose name ends in _S and digits is found
  // in many donors, by both commands, and is not new.
  const named = 'IGHV3-21*01_S0945';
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
  // Every well has the two indices of its row of the sheet.
  const sheet = await table(fs, 'indices.tsv');
  assert.deepEqual([model.wells.get(3).forward, model.wells.get(3).reverse, model.wells.get(3).donor], sheet.rows[2]);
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
    ['IGHV1-2*02', 'IGHV4-34*01'],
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

  // The example: the allele made up one base from IGHV1-2*02 shows that base.
  const database = await readFasta(new Blob([await readFile(new URL('db/kiarva/IGHV.fasta', here))]));
  assert.equal(database.size, 561);
  const known = database.get('IGHV1-2*02');
  const changed = `${known.slice(0, 151)}${known[151] === 'A' ? 'C' : 'A'}${known.slice(152)}`;
  const found = align(known, changed);
  assert.equal(found.differences.length, 1);
  assert.equal(found.differences[0].position, 152);
});

test('regions are found in the allele itself, from its two cysteines and the tryptophan', async () => {
  const database = await readFasta(new Blob([await readFile(new URL('db/kiarva/IGHV.fasta', here))]));
  const sequence = database.get('IGHV1-69*02');
  assert.equal(translate(sequence), 'QVQLVQSGAEVKKPGSSVKVSCKASGGTFSSYTISWVRQAPGQGLEWMGRIIPILGIANYAQKFQGRVTITADKSTSTAYMELSSLRSEDTAVYYCAR');
  assert.deepEqual(anchorsOf(translate(sequence), CHAINS.IGH), { cys1: 22, trp: 36, cys2: 96 });
  const regions = regionsOf(sequence, 'IGH');
  assert.deepEqual(regions.map((region) => [region.name, region.from, region.to]), [
    ['FR1', 1, 66], ['CDR1', 67, 105], ['FR2', 106, 147], ['CDR2', 148, 177], ['FR3', 178, 288], ['CDR3', 289, 296],
  ]);
  const residues = (name) => {
    const region = regions.find((entry) => entry.name === name);
    return translate(sequence.slice(region.from - 1, region.to));
  };
  assert.equal(residues('CDR1'), 'KASGGTFSSYTIS');
  assert.equal(residues('CDR2'), 'RIIPILGIAN');
  assert.equal(regionAt(regions, 150).name, 'CDR2');
  assert.equal(regionAt(regions, 106).name, 'FR2');
  assert.equal(regionAt(null, 150), null);

  // A tryptophan inside CDR1 is not taken for the one that starts FR2.
  const four = regionsOf(database.get('IGHV4-34*01'), 'IGH');
  assert.equal(translate(database.get('IGHV4-34*01').slice(four[1].from - 1, four[1].to)), 'AVYGGSFSGYYWS');

  // Nearly every allele is placed by itself, with loops of the lengths known for heavy chains.
  let own = 0;
  for (const [name, bases] of database) {
    const found = regionsOf(bases, 'IGH');
    if (!found) continue;
    own += 1;
    const [, cdr1, fr2, cdr2] = found;
    assert.ok([13, 14, 15].includes((cdr1.to - cdr1.from + 1) / 3), name);
    assert.equal(fr2.to - fr2.from + 1, 42, name);
    assert.ok((cdr2.to - cdr2.from + 1) / 3 >= 9 && (cdr2.to - cdr2.from + 1) / 3 <= 12, name);
  }
  assert.ok(own >= 0.97 * database.size, `${own} of ${database.size}`);

  // An allele whose second cysteine is changed takes the regions of a sister allele of the same length.
  assert.equal(regionsOf(database.get('IGHV1-3*01_S8894'), 'IGH'), null);
  const borrowed = regionsFor('IGHV1-3*01_S8894', database);
  assert.equal(borrowed.by, 'IGHV1-3*01');
  assert.deepEqual(borrowed.regions, regionsOf(database.get('IGHV1-3*01'), 'IGH'));
  assert.equal(regionsFor('IGHV1-69*02', database).by, 'IGHV1-69*02');
  // An allele with a shifted reading frame is not marked at all.
  assert.equal(regionsFor('IGHV3-20*04_S0679', database), null);

  // Regions are known for heavy-chain V alleles; other names are left alone.
  assert.equal(chainOf('IGHV1-69*02'), 'IGH');
  assert.equal(chainOf('IGKV1-39*01'), null);
  assert.equal(chainOf('IGHD3-10*01'), null);
  assert.equal(regionsFor('IGKV1-39*01', new Map([['IGKV1-39*01', sequence]])), null);

  // What a changed base does to the protein, in codons counted from the first base.
  assert.deepEqual(aminoAcidChange(sequence, 5, 'A'), { codon: 2, from: 'Val', to: 'Asp', bases: ['GTC', 'GAC'] });
  assert.equal(aminoAcidChange(sequence, 6, 'A').to, 'Val');
  assert.equal(aminoAcidChange(sequence, sequence.length, 'A'), null, 'the last codon is not whole');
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
  assert.deepEqual(result.columns, ['allele_a', 'allele_b', 'donors_a', 'donors_b', 'donors_both', 'donors_both_expected', 'phi', 'jaccard', 'p_value', 'q_value']);
  const pairs = pairsOf(result);
  const carriers = carriersOf(await table(fs, 'alleles.tsv.gz'));
  assert.equal(carriers.donors.size, 92);
  assert.equal(carriers.fresh.size, 2);

  // Four neighbouring genes come in two versions of the chromosome, and
  // the new allele of IGHV1-2 lies beside one allele of IGHV1-3.
  const groups = groupsOf(pairs, { atLeast: 0.5, notByChance: true });
  assert.deepEqual(groups.map((group) => group.alleles), [
    ['IGHV1-18*04', 'IGHV3-11*06', 'IGHV3-15*07', 'IGHV3-21*01_S0945'],
    ['IGHV1-18*01', 'IGHV3-11*01', 'IGHV3-15*01', 'IGHV3-21*01'],
    ['IGHV1-2*02_S2215', 'IGHV1-3*02'],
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
  assert.deepEqual(laid[0].genes.map((entry) => entry.gene), ['IGHV5-51', 'IGHV3-48', 'IGHV4-34', 'IGHV3-21', 'IGHV1-18', 'IGHV3-15', 'IGHV3-11', 'IGHV1-3', 'IGHV1-2', 'IGHV6-1']);
});

test('groups are the alleles joined by pairs that hold', () => {
  const pair = (a, b, phi, q) => ({ a, b, phi, q, donorsA: 5, donorsB: 5, both: 4, expected: 1, p: q });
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
  assert.deepEqual(likelyLengths(model.lengths), { from: 17, to: 31 }, JSON.stringify(likelyLengths(model.lengths)));
  assert.equal(information([0.25, 0.25, 0.25, 0.25]), 0);
  assert.equal(information([1, 0, 0, 0]), 2);
  assert.equal(modelOf({ columns: [], rows: [] }), null);

  // The known D alleles are found, also the one whose heptamer differs
  // from the usual one: a signal with another base is still a signal.
  const found = foundOf(await table(fs, 'd-genes.tsv.gz'));
  const fresh = found.filter((entry) => entry.isNew);
  const known = found.filter((entry) => !entry.isNew);
  assert.equal(known.length, 11);
  assert.ok(known.every((entry) => entry.distance === 0 && entry.name.startsWith('IGHD')));
  const unusual = known.find((entry) => entry.name === 'IGHD3-3*01');
  assert.equal(unusual.flanks.pre_heptamer, 'CATGGTG');
  assert.equal(unusual.donors, 91);
  // One sequence is not among the known alleles: one base from an
  // allele of KIARVA, in the eleven donors that carry it. What makes it
  // new is in the gene; around it stand the signals of that gene.
  assert.equal(fresh.length, 1);
  assert.equal(found[0], fresh[0]);
  assert.match(fresh[0].name, /^IGHD6-13\*01_S\d{4}$/);
  assert.equal(fresh[0].nearest, 'IGHD6-13*01');
  assert.equal(fresh[0].distance, 1);
  assert.equal(fresh[0].donors, 11);
  // The reads of every donor that carries it, for the line that shows
  // how they are spread; their median is the number beside it.
  assert.equal(fresh[0].perDonor.length, 11);
  assert.ok(fresh[0].perDonor.every((item) => /^donor-\d+$/.test(item.label) && item.value >= 10));
  assert.equal(fresh[0].reads, fresh[0].perDonor.map((item) => item.value).sort((a, b) => a - b)[5]);
  const nearest = known.find((entry) => entry.name === 'IGHD6-13*01');
  assert.equal(signalDifferences(fresh[0].flanks, nearest.flanks), 0);
  assert.ok(signalDifferences(fresh[0].flanks, unusual.flanks) > 6);
  const beside = besideKnown(align(nearest.sequence, fresh[0].sequence));
  assert.deepEqual(beside.filter((run) => run.differs).map((run) => [run.known, run.bases, run.missing]), [['G', 'T', false]]);
  assert.equal(beside.map((run) => run.bases).join(''), fresh[0].sequence);
  // A base the sequence lacks, and one it has more, are told apart.
  assert.deepEqual(besideKnown(align('ACGTAC', 'ACTAC')).filter((run) => run.differs), [{ bases: 'G', differs: true, missing: true, known: 'G' }]);
  assert.deepEqual(besideKnown(align('ACTAC', 'ACGTAC')).filter((run) => run.differs), [{ bases: 'G', differs: true, missing: false, known: null }]);
  // Its signals fit far better than random bases, as those of the known
  // genes do, and there is no doubt about where it lies.
  assert.ok(fresh[0].signals > 5, String(fresh[0].signals));
  assert.ok(found.every((entry) => entry.signals > 5));
  assert.ok(fresh[0].doubt > 0 && fresh[0].doubt < 1e-6, String(fresh[0].doubt));
});

test('a joined sequence is laid between the two it starts and ends like', () => {
  // The columns of a row say which two and where.
  assert.deepEqual(joinOf({ join_start: 'A*01', join_end: 'A*02', join_between: '2-9' }), { start: 'A*01', end: 'A*02', lastOfStart: 2, firstOfEnd: 9 });
  for (const row of [{}, { join_between: '' }, { join_start: 'A*01', join_between: '2-9' }, { join_start: 'A*01', join_end: 'A*02', join_between: 'x' }]) assert.equal(joinOf(row), null);
  // Over the donors of a sequence: the join in most donors first.
  const rows = [
    { join_start: 'A*01', join_end: 'A*02', join_between: '2-9' },
    { join_start: '', join_end: '', join_between: '' },
    { join_start: 'A*01', join_end: 'A*03', join_between: '4-5' },
    { join_start: 'A*01', join_end: 'A*02', join_between: '2-9' },
  ];
  assert.deepEqual(joinsOf(rows).map((join) => [join.start, join.end, join.donors]), [['A*01', 'A*02', 2], ['A*01', 'A*03', 1]]);
  assert.deepEqual(joinsOf([{ relation: '1 difference' }]), []);
  // The two differ at bases 2 and 9: the sequence has base 2 of the
  // first and base 9 of the second, and no base of neither.
  const laid = between('ACGTACGTTC', 'ACGTACGTAC', 'ATGTACGTTC');
  assert.deepEqual(laid.telling, [
    { position: 2, start: 'C', end: 'T', here: 'C', like: 'start' },
    { position: 9, start: 'A', end: 'T', here: 'T', like: 'end' },
  ]);
  assert.deepEqual([laid.fromStart, laid.fromEnd, laid.neither], [[9], [2], []]);
  // A base that neither has is told as such.
  const off = between('ACGTGCGTTC', 'ACGTACGTAC', 'ATGTACGTTC');
  assert.deepEqual(off.neither, [5]);
  assert.deepEqual(off.telling.map((place) => place.like), ['start', 'end']);
  // Sequences of other lengths, or missing, are not laid beside each other.
  assert.equal(between('ACGT', 'ACG', 'ACGT'), null);
  assert.equal(between('ACGT', null, 'ACGT'), null);
});

test('the reads of a donor say whether a joined sequence is a join or an allele', () => {
  const row = (donor, count, copies, expected, odds, alone = '0') => ({
    case: donor, count: String(count), copies: String(copies), join_start: 'A*01', join_end: 'A*02', join_between: '2-9',
    join_expected_count: String(expected), join_log_odds: odds === null ? '' : String(odds), carriers_not_join: alone,
  });
  // 11 reads where a join gives 9 and a copy 400: the reads of a join.
  assert.deepEqual(readsOf(row('D1', 11, 0.0275, 9, 7.9)), { donor: 'D1', reads: 11, ifJoined: 9, ifAllele: 400, logOdds: 7.9, says: 'join' });
  assert.equal(readsOf(row('D2', 380, 0.95, 9, -6.6)).says, 'allele');
  assert.equal(readsOf(row('D3', 60, 0.15, 9, 1.8)).says, 'open');
  assert.equal(DECIDED, 2);
  // A donor with too few reads of the gene says nothing.
  assert.equal(readsOf(row('D4', 3, '', 9, null)).says, null);
  assert.equal(readsOf(row('D4', 3, '', 9, null)).ifAllele, null);
  // Over the donors of a sequence: the donor in which it looks most
  // like an allele first, and the donors that hold it as one.
  const [join] = joinsOf([row('D1', 11, 0.0275, 9, 7.9, '1'), row('D2', 380, 0.95, 9, -6.6, '1'), row('D3', 60, 0.15, 9, 1.8, '1'), row('D4', 3, '', 9, null, '1')]);
  assert.deepEqual(join.reads.map((donor) => donor.donor), ['D2', 'D4', 'D3', 'D1']);
  assert.equal(join.asAllele, 1);
  assert.deepEqual(verdictOf(join), { join: 1, allele: 1, open: 1, unsaid: 1 });

  // The story over the plate: the two sequences are reported in five
  // donors, the join is seen in two of them, and one more donor has the
  // sequence without the second of the two.
  const reads = { 'A*01': { D1: 400, D2: 410, D5: 390, D6: 380, D7: 420, D9: 800 }, 'A*02': { D1: 380, D2: 370, D5: 400, D6: 410, D7: 390 } };
  const plate = {
    readsIn: (name, donor) => reads[name]?.[donor] ?? null,
    donorsWith: (name) => new Set(Object.keys(reads[name] ?? {})),
  };
  const rows = [row('D1', 11, 0.0275, 9, 7.9, '1'), row('D2', 8, 0.02, 9.2, 8.1, '1'), { case: 'D9', count: '390', copies: '0.975', relation: '2 differences' }];
  const [told] = joinsOf(rows);
  const story = storyOf(told, { rows, ...plate });
  assert.equal(story.withBoth, 5);
  assert.deepEqual(story.donors.map((donor) => [donor.donor, donor.startReads, donor.endReads]), [['D1', 400, 380], ['D2', 410, 370]]);
  assert.ok(Math.abs(story.donors[0].copies - 0.0275) < 1e-9);
  assert.ok(Math.abs(story.donors[0].joinCopies - 9 / 400) < 1e-9);
  assert.deepEqual(story.reads, [8, 11]);
  assert.deepEqual(story.ifJoined, [9, 9.2]);
  // Where it cannot be a join: with its reads, and the one sequence
  // that is there.
  assert.deepEqual(story.standing, [{ donor: 'D9', reads: 390, copies: 0.975, startReads: 800, endReads: null }]);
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
  assert.ok(!plain.columns.includes('absorbed_reads'));
  assert.ok(boosted.columns.includes('absorbed_reads') && boosted.columns.includes('absorbed_sequences'));
  const byKey = (read) => new Map(records(read, ['case', 'allele_name', 'count', 'absorbed_reads', 'db_distance']).map((row) => [`${row.case} ${row.allele_name}`, row]));
  const [before, after] = [byKey(plain), byKey(boosted)];
  // Everything reported without the option is reported with it, with at
  // least as many reads; and some alleles of donors with few reads are new.
  for (const [key, row] of before) {
    assert.ok(after.has(key), key);
    assert.ok(Number(after.get(key).count) >= Number(row.count), key);
    assert.equal(Number(after.get(key).count) - Number(after.get(key).absorbed_reads), Number(row.count), key);
  }
  assert.ok(after.size > before.size);
  const gained = [...after].filter(([key]) => !before.has(key)).map(([, row]) => row);
  assert.ok(gained.every((row) => Number(row.absorbed_reads) > 0 && Number(row.count) >= 5));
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
  const about = { name: 'KIARVA', data_version: '1.0.0' };
  const builtIn = ['IGHV', 'IGHD', 'IGHJ'].map((genes, i) => ({ path: pathOf(about, { genes }), from: FROM_DATABASE, added: i + 1 }));
  // Nothing added: the built-in alleles of the genes the step works on.
  assert.equal(suggestionFor(v, builtIn).path, 'KIARVA-1.0.0-human-IGHV.fasta');
  assert.equal(suggestionFor(d, builtIn).path, 'KIARVA-1.0.0-human-IGHD.fasta');
  // A file of your own comes first, by its name or as the only FASTA.
  const withOwn = (...paths) => [...paths.map((path, i) => ({ path, from: 'you', added: 10 + i })), ...builtIn];
  assert.equal(suggestionFor(v, withOwn('IGKV.fasta')).path, 'IGKV.fasta');
  assert.equal(suggestionFor(v, withOwn('my-database.fa')).path, 'my-database.fa');
  assert.equal(suggestionFor(d, withOwn('TRBD.fasta')).path, 'TRBD.fasta');
  // Your D or J alleles are not taken for V alleles: there the page keeps its own.
  assert.equal(suggestionFor(v, withOwn('IGHD.fasta', 'IGHJ.fasta')).path, 'KIARVA-1.0.0-human-IGHV.fasta');
  assert.equal(suggestionFor(d, withOwn('IGHV.fasta')).path, 'KIARVA-1.0.0-human-IGHD.fasta');
  // What a step made is no database, and without any file there is nothing to suggest.
  assert.equal(suggestionFor(v, [{ path: 'new-alleles.fasta', from: 'alleles', added: 20 }]), null);
  assert.equal(suggestionFor(v, []), null);
});

const fromDisk = async (address) => {
  try {
    const bytes = await readFile(new URL(`../${address}`, import.meta.url));
    return { ok: true, blob: async () => new Blob([bytes]), json: async () => JSON.parse(bytes.toString()) };
  } catch {
    return { ok: false };
  }
};

test('the alleles of the page are the files their manifest describes', async () => {
  const { about, files } = await loadBuiltIn(fromDisk);
  assert.match(about.data_version, /^\d+\.\d+\.\d+$/);
  assert.match(about.source.commit, /^[0-9a-f]{40}$/);
  assert.deepEqual(files.map((file) => file.path), ['IGHV', 'IGHD', 'IGHJ'].map((genes) => `KIARVA-${about.data_version}-human-${genes}.fasta`));
  for (const [i, file] of files.entries()) {
    const bytes = Buffer.from(await file.blob.arrayBuffer());
    // Nothing in a file was changed since it was taken from KIARVA.
    assert.equal(createHash('sha256').update(bytes).digest('hex'), about.files[i].sha256, file.path);
    const names = bytes.toString().split('\n').filter((line) => line.startsWith('>'));
    assert.equal(names.length, about.files[i].alleles);
    assert.ok(names.every((name) => name.startsWith(`>${file.genes}`)));
  }
});

test('without its manifest the page has no alleles of its own, and a missing file is left out', async () => {
  assert.equal(await loadBuiltIn(async () => ({ ok: false })), null);
  assert.equal(await loadBuiltIn(async () => { throw new Error('offline'); }), null);
  const partly = await loadBuiltIn(async (address) => (address.endsWith('IGHD.fasta') ? { ok: false } : fromDisk(address)));
  assert.deepEqual(partly.files.map((file) => file.genes), ['IGHV', 'IGHJ']);
});

test('the alleles of the page are a group of their own in the list of files', () => {
  const of = { commandOf: () => 'search exact', nameOf: () => 'Count known alleles' };
  const files = [
    { path: 'plate.fastq.gz', from: 'you', added: 3 },
    { path: 'KIARVA-1.0.0-human-IGHV.fasta', from: FROM_DATABASE, added: 1 },
    { path: 'KIARVA-1.0.0-human-IGHD.fasta', from: FROM_DATABASE, added: 2 },
  ];
  const groups = groupFiles(files, of);
  assert.deepEqual(groups.map((group) => group.id), ['added', 'database']);
  assert.deepEqual(groups[1].parts[0].files.map((file) => file.path), ['KIARVA-1.0.0-human-IGHV.fasta', 'KIARVA-1.0.0-human-IGHD.fasta']);
});

test('the template of the index sheet has a row for every well, in the order of the plate', async () => {
  const text = sheetTemplate();
  const lines = text.trimEnd().split('\n');
  assert.equal(lines[0], SHEET_COLUMNS.join('\t'));
  assert.equal(lines.length, 97);
  assert.equal(lines[1], '\t\tA1');
  assert.equal(lines[13], '\t\tB1');
  assert.equal(lines[96], '\t\tH12');
  // It is a sheet the page reads back: the wells stand where they are named.
  const table = await readTable(new Blob([text]));
  const model = new PlateModel();
  model.addIndexSheet(table);
  assert.equal(model.wells.size, 96);
  for (const well of model.wells.values()) {
    assert.equal(well.donor, well.place.name);
    assert.equal(well.forward, null);
  }
  const input = stepById('demultiplex').inputs.indices;
  assert.equal(input.template.text(), text);
});

/** A plate of `rows` x `columns` wells told apart by one forward index per column and one reverse index per row. */
function sharedIndexPlate() {
  const forward = ['AAAAAAAA', 'CCCCCCCC', 'GGGGGGGG', 'TTTTTTTT', 'ACACACAC', 'CACACACA', 'AGAGAGAG', 'GAGAGAGA', 'ATATATAT', 'TATATATA', 'CGCGCGCG', 'GCGCGCGC'];
  const reverse = ['AACCGGTT', 'TTGGCCAA', 'ACGTACGT', 'TGCATGCA', 'AAGGAAGG', 'CCTTCCTT', 'GGAAGGAA', 'TTCCTTCC'];
  const rows = [];
  for (let row = 0; row < 8; row++) for (let column = 0; column < 12; column++) rows.push([forward[column], reverse[row], `d${row * 12 + column + 1}`]);
  return { columns: SHEET_COLUMNS, rows };
}

test('the plate keeps the two indices of every well, from the sheet or from the table of the wells', () => {
  const sheet = sharedIndexPlate();
  const fromSheet = new PlateModel();
  fromSheet.addIndexSheet(sheet);
  assert.deepEqual([fromSheet.wells.get(14).forward, fromSheet.wells.get(14).reverse], ['CCCCCCCC', 'TTGGCCAA']);
  // The table of the wells that demultiplexing writes has them too.
  const fromCounts = new PlateModel();
  fromCounts.addReadCounts({ columns: ['well', 'case', 'forward_index', 'reverse_index', 'count', 'mean_length', 'std_length'], rows: [['14', 'd14', 'CCCCCCCC', 'TTGGCCAA', '120', '300.0', '1.0']] });
  assert.deepEqual([fromCounts.wells.get(14).forward, fromCounts.wells.get(14).reverse, fromCounts.wells.get(14).reads], ['CCCCCCCC', 'TTGGCCAA', 120]);
  // A sheet that was not run here adds no well, and is believed only
  // where it names the donor the well holds.
  const later = new PlateModel();
  later.addAlleles('found', { columns: ['well', 'case', 'gene', 'allele_name', 'count'], rows: [['14', 'd14', 'G', 'G*01', '9'], ['15', 'someone else', 'G', 'G*01', '9']] });
  later.addIndices(sheet);
  assert.equal(later.wells.size, 2);
  assert.equal(later.wells.get(14).forward, 'CCCCCCCC');
  assert.equal(later.wells.get(15).forward, undefined);
  assert.deepEqual(designOf(fromSheet), { wells: 96, known: 96, forwards: 12, reverses: 8, shared: true });
  assert.deepEqual(designOf(later), { wells: 2, known: 1, forwards: 1, reverses: 1, shared: false });
});

test('two indices are held against each other base by base', () => {
  assert.equal(indexDistance('ACGT', 'ACGT'), 0);
  assert.equal(indexDistance('ACGT', 'ACGA'), 1);
  assert.equal(indexDistance('ACGT', 'TGCA'), 4);
  // Not to be compared: a missing index, other lengths, a pattern.
  assert.equal(indexDistance('ACGT', null), null);
  assert.equal(indexDistance('ACGT', 'ACG'), null);
  assert.equal(indexDistance('ACG[AT]', 'ACGA'), null);
  assert.equal(indexDistance('ACG[AT]', 'ACG[AT]'), 0);
});

test('a well with few reads of a sequence is tied to a well with many by an index or by lying beside it', () => {
  const model = new PlateModel();
  model.addIndexSheet(sharedIndexPlate());
  // C7 (well 31) holds the sequence; so do, with few reads, C2 (same
  // reverse index), H7 (same forward index), D8 (beside it) and A1 (neither).
  const reads = new Map([[31, 2000], [26, 12], [91, 9], [44, 7], [1, 5], [60, 400]]);
  const spread = spreadOf(model, (well) => reads.get(well) ?? null, { 'G*01': (well) => (well === 26 ? 300 : null) });
  assert.equal(spread.wells.length, 96);
  assert.deepEqual(spread.holders.map((well) => well.place.name), ['C7', 'E12', 'C2', 'H7', 'D8', 'A1']);
  const by = Object.fromEntries(spread.holders.map((well) => [well.place.name, well]));
  assert.equal(by.C7.kind, 'most');
  // E12 has a fifth of the reads of C7: not "much more" in C7.
  assert.ok(2000 < MUCH_MORE * 400);
  assert.equal(by.E12.kind, 'most');
  assert.equal(by.C2.kind, 'tied');
  assert.deepEqual(by.C2.ties.map((tie) => [tie.well.place.name, tie.sameForward, tie.sameReverse, tie.beside]), [['C7', false, true, false]]);
  assert.deepEqual(by.H7.ties.map((tie) => [tie.well.place.name, tie.sameForward, tie.sameReverse, tie.beside]), [['C7', true, false, false]]);
  assert.deepEqual(by.D8.ties.map((tie) => [tie.well.place.name, tie.sameForward, tie.sameReverse, tie.beside]), [['C7', false, false, true]]);
  // A1 shares nothing with C7 or E12, the two wells with ten times its reads.
  assert.equal(by.A1.kind, 'apart');
  assert.deepEqual(by.A1.stronger.map((well) => well.place.name), ['C7', 'E12']);
  assert.equal(by.A1.ties.length, 0);
  assert.equal(by.A1.nearest.well.place.name, 'C7');
  assert.deepEqual([by.A1.nearest.forward, by.A1.nearest.reverse], [4, 6]);
  assert.equal(by.C2.beside['G*01'], 300);
  assert.equal(by.C7.beside['G*01'], 0);
  // Wells on different plates are never beside each other, but share indices.
  const far = tieOf({ well: 1, place: placeOf(1), forward: 'AC', reverse: 'GT' }, { well: 98, place: placeOf(98), forward: 'AC', reverse: 'GG' });
  assert.deepEqual([far.beside, far.sameForward, far.sameReverse, far.reverse], [false, true, false, 1]);
});

test('the genomes at UCSC are files of the page that hold only an address', async () => {
  const files = genomeFiles();
  assert.deepEqual(files.map((file) => file.path), ['hg38.p14.2bit', 'hs1.2bit', 'hg19.p13.plusMT.2bit']);
  for (const [at, file] of files.entries()) {
    assert.equal(file.blob.type, REMOTE);
    assert.equal(await file.blob.text(), GENOMES[at].url);
    // The program knows a genome by the name of its file.
    assert.ok(GENOMES[at].url.endsWith(`/${file.path}`));
  }
  assert.equal(genomeLabel('hs1.2bit'), 'T2T-CHM13 v2.0 (hs1)');
  const listed = files.map((file, i) => ({ ...file, from: FROM_GENOMES, added: i + 1 }));
  assert.ok(listed.every((file) => isGenome(file) && isBuiltIn(file)));
  // The step that locates sequences is given GRCh38 unless a genome was added.
  const input = stepById('genome').inputs.genome;
  assert.equal(suggestionFor(input, listed).path, 'hg38.p14.2bit');
  assert.equal(suggestionFor(input, [{ path: 'macaque.2bit', from: 'you', added: 9 }, ...listed]).path, 'macaque.2bit');
  // They are a group of their own in the list of files.
  const groups = groupFiles(listed, { commandOf: () => null, nameOf: () => null });
  assert.deepEqual(groups.map((group) => group.id), ['genomes']);
});

test('the array index is left out, found out from the reads, or given', async () => {
  const command = findCommand(spec, 'preprocess demultiplex');
  const option = command.arguments.find((argument) => argument.long === 'forward-array-index');
  // The program says that the option may stand alone; the page then
  // offers the three ways, and starts with finding it out.
  assert.equal(option.optional_value, true);
  assert.equal(roleOf(option), 'optional');
  assert.equal(stepById('demultiplex').set['forward-array-index'], 'auto');
  assert.ok(command.arguments.filter((argument) => argument !== option).every((argument) => roleOf(argument) !== 'optional'));
  const line = (value) => commandLine(command, { fastq: 'reads.fastq', indices: 'sheet.tsv', output: 'out.tsv', [option.id]: value }).args.join(' ');
  assert.equal(line(undefined), 'preprocess demultiplex reads.fastq sheet.tsv out.tsv');
  assert.equal(line('auto'), 'preprocess demultiplex reads.fastq sheet.tsv out.tsv --forward-array-index auto');
  assert.equal(line('TTGACCA'), 'preprocess demultiplex reads.fastq sheet.tsv out.tsv --forward-array-index TTGACCA');

  // On the example plate, which has no array index, finding out gives
  // every read to its donor, and the table beside the result says so.
  const fs = await exampleFiles();
  const plain = await run(fs, 'preprocess', 'demultiplex', 'plate.fastq.gz', 'indices.tsv', 'plain.tsv');
  const auto = await run(fs, 'preprocess', 'demultiplex', 'plate.fastq.gz', 'indices.tsv', 'auto.tsv', '--forward-array-index', 'auto');
  assert.equal(auto.code, 0, auto.messages);
  assert.match(auto.out + auto.messages, /The reads have no array index/);
  assert.deepEqual((await table(fs, 'auto.tsv.log')).rows, (await table(fs, 'plain.tsv.log')).rows);
  const found = arrayIndexOf(await table(fs, 'auto.tsv.array-indices.tsv'));
  assert.deepEqual(found, { used: 'none', share: 1, others: [] });
  assert.ok(!fs.files.has('plain.tsv.array-indices.tsv'));
  // With an array index in the reads, the one most reads have is used.
  assert.deepEqual(arrayIndexOf({ columns: ['array_index', 'reads', 'share', 'used'], rows: [['TTGACCA', '900', '0.9', 'yes'], ['CCAGTTA', '100', '0.1', 'no'], ['none', '0', '0', 'no']] }),
    { used: 'TTGACCA', share: 0.9, others: [{ index: 'CCAGTTA', share: 0.1 }] });
  assert.equal(arrayIndexOf({ columns: [], rows: [] }), null);
});

test('every module of the page loads', async () => {
  // The modules that draw are not run by the tests above; a name declared
  // twice or a missing import in one of them stops the whole page.
  const { readdir } = await import('node:fs/promises');
  const runAtOnce = new Set(['main.js', 'worker.js', 'isolate.js']);
  const modules = (await readdir(new URL('js/', here))).filter((name) => name.endsWith('.js') && !runAtOnce.has(name));
  assert.ok(modules.length > 20);
  for (const name of modules) await import(new URL(`js/${name}`, here));
});
