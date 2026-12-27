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
import { gunzipSync, gzipSync } from 'node:zlib';

import { described, differencesOf as differencesIn, laidBeside, namedAfter } from '../js/align.js';
import { between, errorRateOf, joinOf, judgedOf } from '../js/chimera.js';
import { besideKnown, foundOf, information, knownLengths, modelOf, shareOf, signalDifferences, signalPositions, usual } from '../js/dmodel.js';
import { GENOMES, REMOTE, genomeFiles, genomeLabel, isBuiltIn, isGenome, loadBuiltIn, pathOf, suggestionFor } from '../js/database.js';
import { behind, commandFor, countOf, donorsOfPlate, isNothing, listOf, nothing, tablesFor, withName, withNames } from '../js/excluded.js';
import { includedOf } from '../js/excludedview.js';
import { alleleNameOf, readFasta } from '../js/fasta.js';
import { FROM_DATABASE, FROM_GENOMES, Files, MANY_FILES, findFiles, foldKey, groupFiles, isUnfolded } from '../js/files.js';
import { allelesByGene, besideOf, blocksOf, sameGeneOf, stretchesOf, togetherOf } from '../js/haplotypes.js';
import { Screen } from '../js/log.js';
import { GONE, STEPS, stepById, stepCommandOf, stepNameOf } from '../js/pipeline.js';
import { designOf, nearestRead, spreadOf, tieOf, tiesRead } from '../js/onplate.js';
import { METRICS, PlateModel, availableMetrics, isNew, placeOf, plateFrom, scaleOf, sheetTemplate, totals } from '../js/platemodel.js';
import { leftBehind } from '../js/program.js';
import { proteinCells } from '../js/protein.js';
import { BESIDE, LOG_FILE, changesOf, errorSaid, producedBy, shownFirst, writtenAs, writtenBeside } from '../js/runs.js';
import { SHEET_COLUMNS, readSheet, sheetRows } from '../js/sheet.js';
import { arrowBetween, besideWell, spillOn, wellsBehind } from '../js/spillview.js';
import { choicesOf, commandLine, findCommand, firstSentence, roleOf, typed } from '../js/spec.js';
import { chainKnown, regionAt, regionsFor, regionsRead } from '../js/regions.js';
import { blockAt, isBlocked, readIndex } from '../js/bgzf.js';
import { ChangedElsewhere, DEEPEST_FILE, Kept, LARGEST_COPIED, LARGEST_SERVED, MemoryFolder, ServedFolder, filesToKeep, isCopied, isPlainName, isSent, keptAs, newId, ofAnalysis, rememberAnalysis, rememberedAnalysis, servedFolder, whyNotKept } from '../js/kept.js';
import { readTable, records, rowsFrom, rowsIn, sizeOf } from '../js/tables.js';
import { agreementOf, agreementSplit, columnsOf, cyclesOf, differencesOf, differencesSplit, identitiesOf, lowestQualitiesOf, lowestQualitySplit, marksOf, meanOver, mergedReadsOf, outcomesOf, overlapOf, overlapsOf, pairsByDifferencesOf, profileOf, quantilesOf, sampledPairsOf, settingsOf, shareThrough, typicalLengthOf } from '../js/merge.js';
import { arrayIndexOf } from '../js/results.js';
import { cleanName, lastDone, needsOf, orderOf, resultName, stepToBegin, takenFrom } from '../js/series.js';
import { FileSystem, MemoryFile, Wasi } from '../js/wasi.js';
import { crc32, zipOf } from '../js/zip.js';
import { folderServer } from './folder-server.mjs';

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
const blobOf = (fs, path) => new Blob([fs.files.get(path).bytes()]);

/**
 * The table of wells that `preprocess demultiplex` wrote for `output`:
 * the file beside the result that holds one row per well. It is found by
 * what it holds, so that this file of tests does not rest on its name.
 */
async function wellsTableOf(fs, output) {
  for (const path of fs.files.keys()) {
    if (!path.startsWith(output) || path.endsWith('.gz') || path.endsWith('.gzi')) continue;
    const read = await table(fs, path);
    if (read.columns[0] === 'well' && read.columns.includes('mean_length')) return { path, table: read };
  }
  throw new Error(`no table of wells was written for ${output}`);
}
const spec = JSON.parse((await run(new FileSystem(), 'describe')).out);

test('the program says its version and describes its commands', async () => {
  const version = await run(new FileSystem(), '--version');
  assert.equal(version.code, 0);
  assert.match(version.out, /^immunediscover \d+\.\d+\.\d+ \(Rust\), build [0-9a-f]{16}\n$/);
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
  const counts = (await wellsTableOf(fs, 'reads-by-donor.tsv')).table;
  assert.deepEqual(counts.columns, ['well', 'donor', 'forward_index', 'reverse_index', 'count', 'mean_length', 'std_length', 'expected_errors_median', 'overlap_mean', 'overlap_differences_mean', 'reads_with_overlap_differences']);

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
  // What the page draws is what the program wrote: the differences of
  // every row, laid on the nearest allele, give the sequence of the row,
  // and they are as many bases as the distance says.
  const kiarva = await readFasta(new Blob([await readFile(new URL('db/kiarva/IGHV.fasta', here))]));
  let drawn = 0;
  for (const row of records(alleles, ['nearest_allele', 'sequence', 'db_distance', 'db_differences'])) {
    if (!row.sequence) continue;
    const beside = laidBeside(kiarva.get(row.nearest_allele), row.db_differences);
    assert.equal(beside.other.replaceAll('-', ''), row.sequence, row.nearest_allele);
    assert.equal(beside.distance, Number(row.db_distance), row.db_differences);
    drawn += beside.distance > 0 ? 1 : 0;
  }
  assert.equal(drawn, 13);
  assert.ok([...novel.keys()].some((allele) => allele.startsWith('IGHV1-2*02_S')));
  // An allele of the database whose name ends in _S and digits is found
  // in many donors, by both commands, and is not new.
  const named = 'IGHV3-21*01_S0945';
  assert.ok(!novel.has(named));
  assert.ok(alleles.rows.filter((row) => row[name] === named).length > 20);

  // The plate, as the page shows it: the wells that were given reads,
  // and from the sheet the wells in use that were given none.
  const model = new PlateModel();
  model.addReadCounts(counts);
  assert.equal(model.addIndexSheet(await readSheet(blobOf(fs, 'indices.tsv'))), null);
  model.addAlleles('known', await table(fs, 'known-alleles.tsv.gz'));
  // The exact search says of every donor whether it may hold reads of
  // another well. On the example none does: a donor has one allele with
  // few reads at most.
  assert.ok(availableMetrics(model).some((metric) => metric.id === 'few'));
  assert.ok([...model.wells.values()].filter((well) => well.known).every((well) => well.spill && !well.spill.possible && well.spill.from.length === 0 && well.spill.few <= 2));
  assert.deepEqual(spillOn(model, 0), []);
  model.addAlleles('found', alleles);
  model.addGenotypes(await table(fs, 'genotypes.tsv'));
  assert.equal(model.wells.size, 96);
  assert.equal(model.plates(), 1);
  // Every well has the two indices of its row of the sheet.
  const sheet = await table(fs, 'indices.tsv');
  assert.deepEqual([model.wells.get(3).forward, model.wells.get(3).reverse, model.wells.get(3).donor], sheet.rows[2]);
  const plate = totals(model);
  // Two wells of the sheet were given no read: the table of wells says so.
  assert.equal(counts.rows.length, 96);
  assert.equal(plate.empty, 2);
  assert.deepEqual(plate.low.map((well) => well.well), [30, 67]);
  // The reads of the example were not merged by this program: how sure
  // they are is known per well, how their pairs differed is not.
  assert.deepEqual(availableMetrics(model).map((metric) => metric.id), ['reads', 'readErrors', 'known', 'few', 'new', 'found', 'errors', 'heterozygous']);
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
  // The same shows right after the reads are split into donors, over all reads of a well.
  const readErrors = (number) => availableMetrics(model).find((m) => m.id === 'readErrors').value(model.wells.get(number));
  assert.ok(readErrors(12) > 3 * readErrors(11), `${readErrors(12)} against ${readErrors(11)}`);
});

/**
 * Run the program as the page does (worker.js): on a file system of its
 * own that holds `files` (path -> bytes), none of which it can change.
 * Gives what the engine reports of a run: its exit code, the files it
 * wrote and the paths it removed.
 */
async function runAsPage(files, ...args) {
  const fs = new FileSystem();
  for (const [path, bytes] of files) fs.put(path, Object.assign(new MemoryFile(bytes), { readOnly: true }));
  const done = await run(fs, ...args);
  const { written, removed } = leftBehind(fs);
  return { ...done, files: written.map(({ path, bytes }) => ({ path, blob: new Blob([bytes]) })), removed };
}

/** The files of a page, by path, after what a run leaves (`changesOf`) is taken over. */
async function taken(files, result) {
  const next = new Map(files);
  const { written, removed } = changesOf(result);
  for (const path of removed) next.delete(path);
  for (const file of written) next.set(file.path, new Uint8Array(await file.blob.arrayBuffer()));
  return next;
}

test('a run has removed only the files that were there when it began', () => {
  const fs = new FileSystem();
  fs.put('plate.fastq.gz', new MemoryFile(new Uint8Array([1])));
  fs.put('old.tsv', new MemoryFile(new Uint8Array([2])));
  // The run removes a file it was given, and makes and removes two of its
  // own: a .part file it renamed and the lock of its result.
  fs.files.delete('old.tsv');
  fs.place('reads.tsv.gz', new MemoryFile(new Uint8Array([3])));
  fs.removed = new Set(['old.tsv', 'reads.tsv.gz.part', 'reads.tsv.gz.lock']);
  assert.deepEqual(leftBehind(fs).removed, ['old.tsv']);
});

test('the page takes the lock of a result by the rule of the program', async () => {
  // The first line of every lock, as the program writes it (src/io/lock.rs).
  const source = await readFile(new URL('../src/io/lock.rs', here), 'utf8');
  const firstLine = /pub const FIRST_LINE: &str =\s*"([^"]+)";/.exec(source)[1];
  const fasta = (name, bases) => new TextEncoder().encode(`>${name}\n${bases}\n`);
  const files = new Map([['a.fasta', fasta('IGHV1-1*01', 'ACGT'.repeat(8))], ['b.fasta', fasta('IGHV1-2*01', 'ACGA'.repeat(8))]]);
  const merge = ['--no-log', 'fasta', 'merge', 'a.fasta', 'b.fasta', 'merged.fasta'];
  // A file of the user's under the name of the lock, with a number in it: left as it is, and the step refused.
  const own = new Map([...files, ['merged.fasta.lock', new TextEncoder().encode('4711\n')]]);
  const refused = await runAsPage(own, ...merge);
  assert.notEqual(refused.code, 0);
  assert.match(refused.messages, /merged\.fasta\.lock: while the result merged\.fasta is written, the run keeps its lock under this name, and what lies there is no lock of immunediscover/);
  assert.deepEqual([refused.removed, refused.files.map((file) => file.path)], [[], []]);
  // A lock that a run of the page left behind is taken over.
  const left = new Map([...files, ['merged.fasta.lock', new TextEncoder().encode(`${firstLine}\n1\n`)]]);
  const taken = await runAsPage(left, ...merge);
  assert.equal(taken.code, 0, taken.messages);
  assert.deepEqual(taken.removed, ['merged.fasta.lock']);
});

test('a step that is run a second time computes nothing', async () => {
  const example = await exampleFiles();
  let files = new Map([...example.files].map(([path, file]) => [path, file.bytes()]));
  const demultiplex = ['preprocess', 'demultiplex', 'plate.fastq.gz', 'indices.tsv', 'reads.tsv'];
  const first = await runAsPage(files, ...demultiplex);
  assert.equal(first.code, 0, first.messages);
  const paths = (result) => result.files.map((file) => file.path).filter((path) => path !== LOG_FILE);
  // The run wrote its result, and the page takes what the run reports.
  const result = writtenAs('reads.tsv', (path) => paths(first).includes(path));
  assert.equal(result, 'reads.tsv.gz');
  assert.deepEqual(producedBy({ wrote: paths(first), result, own: [] }), { computed: true, produced: paths(first) });
  assert.equal(shownFirst(paths(first), result), 'reads.tsv.gz');
  files = await taken(files, first);
  // The record of the run lies beside its result, with a checksum for every file.
  const record = await readTable(new Blob([files.get('reads.tsv.run.tsv')]));
  assert.deepEqual(record.rows.filter((row) => row[0] === 'read').map((row) => row[1]), ['indices.tsv', 'plate.fastq.gz']);
  assert.ok(record.rows.some((row) => row[0] === 'wrote' && row[1] === 'reads.tsv.gz' && /^[0-9a-f]{32}$/.test(row[2])));

  // Run again on the same files, it does not write the result again:
  // what the step wrote before is still what it wrote.
  const second = await runAsPage(files, ...demultiplex);
  assert.equal(second.code, 0, second.messages);
  assert.ok(!paths(second).includes('reads.tsv.gz'));
  assert.deepEqual(second.removed, []);
  const own = paths(first).map((path) => ({ path, run: 1 }));
  const again = producedBy({ wrote: paths(second), result, own });
  assert.deepEqual([again.computed, again.produced], [false, paths(first)]);
  assert.deepEqual((await taken(files, second)).get('reads.tsv.gz'), files.get('reads.tsv.gz'));
  // Another setting, and it is computed anew.
  const other = await runAsPage(files, ...demultiplex, '--min-length', '100');
  assert.equal(other.code, 0, other.messages);
  assert.ok(paths(other).includes('reads.tsv.gz'));
  assert.equal(producedBy({ wrote: paths(other), result, own }).computed, true);
});

test('a run that fails leaves its lines in the log and nothing else', async () => {
  const example = await exampleFiles();
  const files = new Map([...example.files].map(([path, file]) => [path, file.bytes()]));
  // The sheet is given where the reads belong: the program stops with an error.
  const failed = await runAsPage(files, 'preprocess', 'demultiplex', 'indices.tsv', 'indices.tsv', 'reads.tsv');
  assert.equal(failed.code, 1, failed.messages);
  const left = changesOf(failed);
  assert.deepEqual(left.written.map((file) => file.path), [LOG_FILE]);
  assert.deepEqual(left.removed, []);
  // The message of the program is what the page shows, from the line that begins with "error".
  assert.equal(errorSaid('Reading\nerror: the file is no table\n  give a table\n\nFor more information, try \'--help\'.\n'), 'the file is no table\n  give a table');
  assert.equal(errorSaid('Reading\nDone\n'), null);
  assert.ok(errorSaid(new Screen().plain() + failed.messages.replace(/\x1b\[[0-9;]*m/g, '')) !== null, failed.messages);
  // Whatever a failed or stopped run reports, files it wrote or removed are not taken over.
  const broken = { code: null, crash: 'unreachable', files: [{ path: 'reads.tsv.gz', blob: new Blob(['half']) }, { path: LOG_FILE, blob: new Blob(['log']) }], removed: ['indices.tsv'] };
  assert.deepEqual(changesOf(broken), { written: [broken.files[1]], removed: [] });
  assert.deepEqual(changesOf({ code: 0, files: broken.files, removed: ['old.tsv'] }), { written: broken.files, removed: ['old.tsv'] });
});

test('a table beside a result is found among the files its step wrote', () => {
  const wrote = ['reads.tsv.gz', 'reads.tsv.gz.gzi', 'reads.tsv.wells.tsv', 'reads.tsv.reads.tsv', 'reads.tsv.run.tsv'];
  assert.equal(writtenBeside(wrote, BESIDE.wells, 'reads.tsv.gz'), 'reads.tsv.wells.tsv');
  assert.equal(writtenBeside(wrote, BESIDE.outcomes, 'reads.tsv.gz'), 'reads.tsv.reads.tsv');
  assert.equal(writtenBeside(wrote, BESIDE.arrayIndices, 'reads.tsv.gz'), null);
  // However the name of the result goes into the name of the table, and packed or not.
  assert.equal(writtenBeside(['plate.wells.tsv.gz', 'plate.tsv.gz'], BESIDE.wells, 'plate.tsv.gz'), 'plate.wells.tsv.gz');
  // A result that is itself named like such a table is not taken for it.
  assert.equal(writtenBeside(['x.reads.tsv.gz', 'x.reads.tsv.reads.tsv'], BESIDE.outcomes, 'x.reads.tsv.gz'), 'x.reads.tsv.reads.tsv');
  assert.equal(writtenBeside(['x.reads.tsv.gz'], BESIDE.outcomes, 'x.reads.tsv.gz'), null);
  // The tables of "Merge read pairs" are told apart by their endings.
  const merged = ['m.fastq.gz', 'm.fastq.gz.pairs.tsv', 'm.fastq.gz.sampled-pairs.tsv', 'm.fastq.gz.qualities.tsv', 'm.fastq.gz.lowest-qualities.tsv', 'm.fastq.gz.two-reads.tsv'];
  assert.equal(writtenBeside(merged, BESIDE.pairs, 'm.fastq.gz'), 'm.fastq.gz.pairs.tsv');
  assert.equal(writtenBeside(merged, BESIDE.sampledPairs, 'm.fastq.gz'), 'm.fastq.gz.sampled-pairs.tsv');
  assert.equal(writtenBeside(merged, BESIDE.qualities, 'm.fastq.gz'), 'm.fastq.gz.qualities.tsv');
  assert.equal(writtenBeside(merged, BESIDE.lowestQualities, 'm.fastq.gz'), 'm.fastq.gz.lowest-qualities.tsv');
  assert.equal(writtenBeside(merged, BESIDE.twoReads, 'm.fastq.gz'), 'm.fastq.gz.two-reads.tsv');
  // No two endings can be taken for each other.
  const endings = Object.values(BESIDE);
  for (const one of endings) for (const other of endings) assert.ok(one === other || !`x${one}`.endsWith(other), `${one} ${other}`);
  // A result is written under its name, or packed; the first file shown is the result.
  assert.equal(writtenAs('alleles.tsv', (path) => path === 'alleles.tsv.gz'), 'alleles.tsv.gz');
  assert.equal(writtenAs('merged.fastq.gz', (path) => path === 'merged.fastq.gz'), 'merged.fastq.gz');
  assert.equal(writtenAs('alleles.tsv', () => false), null);
  assert.equal(writtenAs(undefined, () => true), null);
  // As the program takes a name that was typed: without the blanks around it, and as a path.
  for (const typed of ['alleles.tsv ', ' alleles.tsv', './alleles.tsv', 'x/..//alleles.tsv']) assert.equal(writtenAs(typed, (path) => path === 'alleles.tsv.gz'), 'alleles.tsv.gz', typed);
  assert.equal(writtenAs(' ', () => true), null);
  assert.equal(shownFirst(['a.wells.tsv', 'a.tsv.gz'], 'a.tsv.gz'), 'a.tsv.gz');
  assert.equal(shownFirst(['a.wells.tsv'], null), 'a.wells.tsv');
  assert.equal(shownFirst([], 'a.tsv.gz'), null);
  // A command without a result the page knows by name has computed when it wrote anything.
  assert.deepEqual(producedBy({ wrote: ['merged.fasta'], result: null, own: [] }), { computed: true, produced: ['merged.fasta'] });
  assert.deepEqual(producedBy({ wrote: [], result: null, own: [{ path: 'merged.fasta', run: 1 }] }), { computed: false, produced: ['merged.fasta'] });
  // A result that was there already was written by one run: what other runs of the step left beside theirs is not shown with it.
  const own = [{ path: 'a.tsv', run: 1 }, { path: 'a.wells.tsv', run: 1 }, { path: 'b.tsv', run: 3 }, { path: 'b.wells.tsv', run: 3 }];
  assert.deepEqual(producedBy({ wrote: [], result: 'a.tsv', own }).produced, ['a.tsv', 'a.wells.tsv']);
  assert.deepEqual(producedBy({ wrote: [], result: 'b.tsv', own }).produced, ['b.tsv', 'b.wells.tsv']);
  assert.deepEqual(producedBy({ wrote: [], result: null, own }).produced, ['b.tsv', 'b.wells.tsv']);
});

test('a file that is added never takes the place of one the program wrote', () => {
  const files = new Files();
  files.bring([{ path: 'v.fasta', blob: new Blob(['>v\n']), from: FROM_DATABASE }]);
  files.write([{ path: 'alleles.tsv.gz', blob: new Blob(['of the step']) }, { path: LOG_FILE, blob: new Blob(['log']) }], 'alleles');
  const named = (name) => new File(['added'], name);
  assert.equal(files.add(named('alleles.tsv.gz'), 'you'), 'alleles-added.tsv.gz');
  assert.equal(files.isFrom('alleles.tsv.gz', 'alleles'), true);
  assert.equal(files.add(named(LOG_FILE), 'you'), 'immunediscover-added.log');
  // One that was added before, or came with the page, is replaced: it is added again to be another one.
  assert.equal(files.add(named('v.fasta'), 'you'), 'v.fasta');
  assert.equal(files.add(named('alleles.tsv.gz'), 'you'), 'alleles-added.tsv.gz');
  assert.equal(files.all.size, 5);
  // The name keeps its ending, whatever it is.
  files.write(['x', 'reads.wells.tsv', 'a-added.tsv', 'a.tsv'].map((path) => ({ path, blob: new Blob([]) })), 'exact');
  assert.deepEqual(['x', 'reads.wells.tsv', 'a.tsv'].map((name) => files.add(named(name), 'you')), ['x-added', 'reads.wells-added.tsv', 'a-added-2.tsv']);
});

test('with a blank line in the index sheet, the page shows every donor on the well the program gave it', async () => {
  // The sheet of the example with an empty line after its second row.
  const fs = await exampleFiles();
  const lines = new TextDecoder().decode(fs.files.get('indices.tsv').bytes()).split('\n');
  assert.equal(lines[2].split('\t')[2], 'donor-02');
  const sheet = [...lines.slice(0, 3), '', ...lines.slice(3)].join('\n');
  fs.put('indices.tsv', new MemoryFile(new TextEncoder().encode(sheet)));
  const done = await run(fs, 'preprocess', 'demultiplex', 'plate.fastq.gz', 'indices.tsv', 'reads.tsv');
  assert.equal(done.code, 0, done.messages);
  const wells = (await wellsTableOf(fs, 'reads.tsv')).table;
  const { model, notes } = await plateFrom({ wells, sheet: { name: 'indices.tsv', blob: blobOf(fs, 'indices.tsv') } });
  assert.deepEqual(notes, []);
  // The program: the donor of line n of the sheet (the header is line 0) is well n.
  const given = records(wells, ['well', 'donor', 'count']);
  assert.equal(given.length, 96);
  assert.deepEqual(given.filter((row) => row.count === '0').map((row) => row.donor), ['blank-48', 'blank-96']);
  for (const row of given) {
    assert.equal(lines[Number(row.well) - (Number(row.well) > 3 ? 1 : 0)].split('\t')[2], row.donor, `well ${row.well}`);
    // The page: the same donor on the same well, with the reads the program counted.
    const well = model.wells.get(Number(row.well));
    assert.deepEqual([well.donor, well.reads], [row.donor, Number(row.count)], `well ${row.well}`);
  }
  // 96 donors on wells 1, 2 and 4 to 97: the blank line is a place without a well, and the last donor begins a second plate.
  assert.equal(model.wells.size, 96);
  assert.equal(model.wells.has(3), false);
  assert.deepEqual([model.wells.get(2).donor, model.wells.get(4).donor, model.wells.get(97).donor], ['donor-02', 'donor-03', lines[96].split('\t')[2]]);
  assert.deepEqual([model.wells.get(4).place.name, model.wells.get(97).place], ['A4', { plate: 1, row: 0, column: 0, name: 'A1' }]);
  assert.equal(model.plates(), 2);
});

test('analyses are kept in the folder of the server that hands out the page', async () => {
  // The page learns from a note in it that its server has such a folder, and how it is called.
  const page = (note) => ({ querySelector: (selector) => (selector === 'meta[name="immunediscover-workdir"]' ? note : null) });
  assert.equal(servedFolder(page(null)), null);
  assert.equal(servedFolder(undefined), null);
  const served = servedFolder(page({ content: '/data/plates' }));
  assert.equal(served.shown, '/data/plates');
  assert.equal(served.folder.address, 'workdir/');

  const server = folderServer();
  const kept = new Kept(new ServedFolder('workdir/', server.ask), () => 7);
  assert.deepEqual(await kept.list(), []);
  const blob = (text) => new Blob([text]);
  const id = newId(new Date(2026, 2, 9, 14, 15, 2));
  // The folders of analyses lie in the order they were begun in.
  assert.match(id, /^2026-03-09-141502-[0-9a-z]{6}$/);
  await kept.save(id, { name: 'plate7', created: 5, steps: ['merge'] }, [
    { path: 'merged.fastq.gz', blob: blob('reads'), from: 'merge', added: 1, copied: true },
    { path: 'plate_R1.fastq.gz', blob: blob('large'), from: 'you', added: 2, copied: false },
  ]);
  // They are files of that folder: one folder per analysis, its files under their names.
  assert.deepEqual([...server.files.keys()].sort(), [`workdir/${id}/analysis.json`, `workdir/${id}/files/merged.fastq.gz`]);
  assert.equal(await server.files.get(`workdir/${id}/files/merged.fastq.gz`).text(), 'reads');
  // The description is written last: it names only files that are there.
  assert.equal(server.asked.at(-1), `PUT workdir/${id}/analysis.json`);

  // Another browser finds it there and opens it.
  const elsewhere = new Kept(new ServedFolder('workdir/', server.ask));
  assert.deepEqual((await elsewhere.list()).map((entry) => [entry.id, entry.name, entry.steps]), [[id, 'plate7', ['merge']]]);
  const opened = await elsewhere.open(id);
  assert.deepEqual(opened.files.map((file) => file.path), ['merged.fastq.gz']);
  assert.equal(await opened.files[0].blob.text(), 'reads');
  assert.deepEqual(opened.missing, [{ path: 'plate_R1.fastq.gz', from: 'you', added: 2, size: 5, copied: false, why: 'large' }]);
  // Something else that lies in the folder is no analysis.
  server.files.set('workdir/notes/readme.txt', blob('ours'));
  assert.deepEqual((await elsewhere.list()).map((entry) => entry.id), [id]);

  // Removed, its folder is gone, and nothing else.
  await elsewhere.remove(id);
  assert.deepEqual([...server.files.keys()], ['workdir/notes/readme.txt']);
  assert.deepEqual(await kept.list(), []);

  // A server that does not take a file says why, in its words; one that is gone is named.
  const full = new ServedFolder('workdir/', async (address, { method = 'GET' } = {}) => (method === 'PUT'
    ? new Response('The file could not be written: no space left on the disk.\n', { status: 500 })
    : new Response('', { status: 404 })));
  await assert.rejects(new Kept(full).save(id, {}, [{ path: 'a.tsv', blob: blob('a'), from: 'merge', added: 1, copied: true }]), /no space left on the disk/);
  const gone = new ServedFolder('workdir/', async () => { throw new TypeError('Failed to fetch'); });
  await assert.rejects(gone.write('a.tsv', blob('a')), /the server of this page does not answer/);
  // A file or a folder that is not there is none; a server that does not answer is no empty folder.
  const empty = new ServedFolder('workdir/', server.ask);
  assert.equal(await empty.read('a.tsv'), null);
  assert.deepEqual(await (await empty.folder('none')).names(), []);
  await assert.rejects(gone.names(), /the server of this page does not answer/);
  await assert.rejects(gone.read('a.tsv'), /the server of this page does not answer/);
  await assert.rejects(new Kept(gone).list(), /the server of this page does not answer/);
  const refusing = new ServedFolder('workdir/', async () => new Response('The folder for the analyses is open to the page of this server only.\n', { status: 403 }));
  await assert.rejects(refusing.read('a.tsv'), /open to the page of this server only/);

  // No file above 500 MB goes to the folder of a server, whether it was added or written by a step.
  assert.equal(LARGEST_SERVED, 500 * 1024 * 1024);
  assert.equal(isSent({ from: 'you', blob: { size: LARGEST_SERVED } }), true);
  assert.equal(isSent({ from: 'merge', blob: { size: LARGEST_SERVED + 1 } }), false);
  assert.equal(isSent({ from: 'you', blob: { size: 300 } }, 200), false);

  // A browser notes which analysis it worked on last; where it can keep no notes, none.
  const notes = new Map();
  const store = { setItem: (key, value) => notes.set(key, value), getItem: (key) => notes.get(key) ?? null, removeItem: (key) => notes.delete(key) };
  assert.equal(rememberedAnalysis(store), null);
  rememberAnalysis(id, store);
  assert.equal(rememberedAnalysis(store), id);
  rememberAnalysis(null, store);
  assert.equal(rememberedAnalysis(store), null);
  const refuses = { setItem: () => { throw new Error('no'); }, getItem: () => { throw new Error('no'); }, removeItem: () => {} };
  rememberAnalysis(id, refuses);
  assert.equal(rememberedAnalysis(refuses), null);
});

test('an analysis is kept with its files, opened again, and removed', async () => {
  const folder = new MemoryFolder();
  let time = 0;
  const clock = () => ++time;
  const kept = new Kept(folder, clock);
  assert.deepEqual(await kept.list(), []);
  const blob = (text) => new Blob([text]);
  const files = [
    { path: 'indices.tsv', blob: blob('donor\nD1\n'), from: 'you', added: 1, copied: true },
    { path: 'plate.fastq.gz', blob: blob('reads'), from: 'you', added: 2, copied: false },
    { path: 'out/alleles.tsv.gz', blob: blob('first'), from: 'alleles', added: 3, copied: true },
  ];
  const id = newId();
  await kept.save(id, { name: 'plate7', created: 5, steps: ['alleles'], runs: { alleles: { status: 'done' } } }, files);
  const [listed] = await kept.list();
  assert.deepEqual([listed.id, listed.name, listed.steps], [id, 'plate7', ['alleles']]);
  // The size counts what is stored, not the reads that stay on the disk.
  assert.equal(listed.bytes, 9 + 5);

  // Opened by a page that knows nothing yet: the files, and which were not copied.
  const again = new Kept(folder, clock);
  const opened = await again.open(id);
  assert.deepEqual(opened.files.map((file) => [file.path, file.from, file.added]), [['indices.tsv', 'you', 1], ['out/alleles.tsv.gz', 'alleles', 3]]);
  assert.equal(await opened.files[1].blob.text(), 'first');
  assert.deepEqual(opened.missing, [{ path: 'plate.fastq.gz', from: 'you', added: 2, size: 5, copied: false, why: 'large' }]);
  assert.equal(opened.about.runs.alleles.status, 'done');
  // Each file lies under its own name, in its folders.
  const store = await (await folder.folder(id)).folder('files');
  assert.deepEqual([...store.entries.keys()], ['indices.tsv', 'out']);
  assert.equal(await (await (await store.folder('out')).read('alleles.tsv.gz')).text(), 'first');

  // Kept again: only what changed is written, and what is gone is removed.
  // The reads the page did not get stay part of the analysis.
  await again.save(id, opened.about, [
    { ...files[0] },
    { path: 'out/alleles.tsv.gz', blob: blob('second run'), from: 'alleles', added: 7, copied: true },
  ]);
  // The new table lies in a folder of its own, and the one it replaces is gone.
  const analysis = await folder.folder(id);
  const [, , newer] = [...analysis.entries.keys()];
  assert.match(newer, /^files-\d+-[a-z0-9]+$/);
  assert.deepEqual([...analysis.entries.keys()], ['files', 'analysis.json', newer]);
  assert.deepEqual([...store.entries.keys(), ...(await store.folder('out')).entries.keys()], ['indices.tsv', 'out']);
  assert.equal(await (await (await (await analysis.folder(newer)).folder('out')).read('alleles.tsv.gz')).text(), 'second run');
  const third = await new Kept(folder).open(id);
  assert.deepEqual(third.files.map((file) => file.path), ['indices.tsv', 'out/alleles.tsv.gz']);
  assert.equal(await third.files[1].blob.text(), 'second run');
  assert.deepEqual(third.missing.map((file) => [file.path, file.why]), [['plate.fastq.gz', 'large']]);
  // A file that is added again is part of the analysis as any other.
  const fourth = new Kept(folder, clock);
  const reopened = await fourth.open(id);
  await fourth.save(id, reopened.about, [...reopened.files.map((file) => ({ ...file, copied: true })), { path: 'plate.fastq.gz', blob: blob('reads'), from: 'you', added: 9, copied: true }]);
  const fifth = await new Kept(folder).open(id);
  assert.deepEqual(fifth.files.map((file) => file.path), ['indices.tsv', 'out/alleles.tsv.gz', 'plate.fastq.gz']);
  assert.deepEqual(fifth.missing, []);

  // The one worked on last comes first; one that is removed is gone.
  const other = newId();
  await kept.save(other, { name: '', created: 9, steps: [] }, []);
  assert.deepEqual((await kept.list()).map((entry) => entry.id), [other, id]);
  await kept.remove(other);
  assert.deepEqual((await kept.list()).map((entry) => entry.id), [id]);
  assert.equal(await kept.open(other), null);

  // What the page brings is no part of an analysis; large files added by hand are not copied.
  assert.equal(ofAnalysis({ from: 'database' }, ['database', 'genome']), false);
  assert.equal(ofAnalysis({ from: 'alleles' }, ['database', 'genome']), true);
  assert.equal(isCopied({ from: 'you', blob: { size: 300 } }, ['you', 'example'], 200), false);
  assert.equal(isCopied({ from: 'you', blob: { size: 100 } }, ['you', 'example'], 200), true);
  assert.equal(isCopied({ from: 'alleles', blob: { size: 300 } }, ['you', 'example'], 200), true);
});

test('the work files of the program are not kept, and a file whose name the folder does not take is named', async () => {
  const blob = (text) => new Blob([text]);
  const copied = (file) => isSent(file);
  // What "Find new alleles" leaves in its work folder is found again when it is needed, and is not kept.
  const files = filesToKeep([
    { path: 'IGHV.fasta', blob: blob('>a\nACGT\n'), from: 'database', added: 0 },
    { path: '.immunediscover/alleles/27f16c782781cac1/IGHV-with-flanks.fasta', blob: blob('>a\nACGT\n'), from: 'alleles', added: 1 },
    { path: 'alleles.tsv.gz', blob: blob('new'), from: 'alleles', added: 2 },
    { path: 'plate 1 (run A).fastq.gz', blob: blob('reads'), from: 'you', added: 3 },
    { path: 'split/donor-01.fastq.gz', blob: blob('reads'), from: 'split', added: 4 },
    { path: `${'名'.repeat(86)}`, blob: blob('long'), from: 'you', added: 5 },
    { path: 'a/b/c/d/e/f/g.tsv', blob: blob('deep'), from: 'you', added: 6 },
    { path: 'big.fastq', blob: { size: LARGEST_SERVED + 1 }, from: 'you', added: 7 },
  ], { own: ['database', 'genome'], copied });
  assert.deepEqual(files.map((file) => [file.path.slice(0, 24), file.copied, file.why ?? null]), [
    ['alleles.tsv.gz', true, null], ['plate 1 (run A).fastq.gz', true, null], ['split/donor-01.fastq.gz', true, null],
    ['名'.repeat(24), false, 'name'], ['a/b/c/d/e/f/g.tsv', false, 'name'], ['big.fastq', false, 'large'],
  ]);
  // Six folders and names below `files/`: the server takes eight below its folder, two of which are the analysis and `files`.
  assert.equal(DEEPEST_FILE, 6);
  assert.deepEqual(keptAs('a/b/c/d/e/f.tsv'), ['a', 'b', 'c', 'd', 'e', 'f.tsv']);
  assert.equal(keptAs('a/b/c/d/e/f/g.tsv'), null);
  assert.equal(keptAs('split/.hidden'), null);
  assert.equal(keptAs('split//donor'), null);

  // The rest of the analysis is kept, and the file that is not stays named.
  const server = folderServer();
  const id = newId();
  await new Kept(new ServedFolder('workdir/', server.ask)).save(id, { name: 'plate' }, files.slice(0, 4));
  assert.deepEqual([...server.files.keys()].sort(), [
    `workdir/${id}/analysis.json`, `workdir/${id}/files/alleles.tsv.gz`, `workdir/${id}/files/plate 1 (run A).fastq.gz`, `workdir/${id}/files/split/donor-01.fastq.gz`,
  ]);
  const opened = await new Kept(new ServedFolder('workdir/', server.ask)).open(id);
  assert.deepEqual(opened.missing.map((file) => [file.path, file.why]), [['名'.repeat(86), 'name']]);
  // Kept from files that were not sorted so, it is the same: the work file is left out, the long name is named.
  const again = newId();
  const unsorted = [
    { path: '.immunediscover/alleles/x.fasta', blob: blob('>a\nACGT\n'), from: 'alleles', added: 1, copied: true },
    { path: 'alleles.tsv.gz', blob: blob('new'), from: 'alleles', added: 2, copied: true },
    { path: '名'.repeat(86), blob: blob('long'), from: 'you', added: 3, copied: true },
  ];
  await new Kept(new ServedFolder('workdir/', server.ask)).save(again, { name: 'plate' }, unsorted);
  const reopened = await new Kept(new ServedFolder('workdir/', server.ask)).open(again);
  assert.deepEqual([reopened.files.map((file) => file.path), reopened.missing.map((file) => [file.path, file.why])], [['alleles.tsv.gz'], [['名'.repeat(86), 'name']]]);
});

test('a file that could not be read when the analysis was opened stays part of it', async () => {
  const folder = new MemoryFolder();
  const blob = (text) => new Blob([text]);
  const id = newId();
  await new Kept(folder).save(id, { name: 'plate' }, [
    { path: 'exact.tsv.gz', blob: blob('known'), from: 'exact', added: 1, copied: true },
    { path: 'out/alleles.tsv.gz', blob: blob('new'), from: 'alleles', added: 2, copied: true },
    { path: 'gone.tsv', blob: blob('gone'), from: 'exact', added: 3, copied: true },
  ]);
  const store = await (await folder.folder(id)).folder('files');
  await store.remove('gone.tsv');
  // Reading the table fails once.
  const out = await store.folder('out');
  const read = out.read.bind(out);
  let failed = false;
  out.read = async (name) => {
    if (failed) return read(name);
    failed = true;
    throw new Error('the file could not be read');
  };
  const page = new Kept(folder);
  const opened = await page.open(id);
  assert.deepEqual(opened.files.map((file) => file.path), ['exact.tsv.gz']);
  assert.deepEqual(opened.missing, [
    { path: 'out/alleles.tsv.gz', from: 'alleles', added: 2, size: 3, copied: true, folder: 'files', why: 'unread', error: 'the file could not be read' },
    { path: 'gone.tsv', from: 'exact', added: 3, size: 4, copied: true, folder: 'files', why: 'gone' },
  ]);
  // Kept again with what the page holds: the table that was not read is not removed, and both stay named.
  await page.save(id, opened.about, opened.files.map((file) => ({ ...file, copied: true })));
  const again = await new Kept(folder).open(id);
  assert.deepEqual(again.files.map((file) => file.path), ['exact.tsv.gz', 'out/alleles.tsv.gz']);
  assert.deepEqual(again.missing.map((file) => [file.path, file.why]), [['gone.tsv', 'gone']]);
  // What the page says of each.
  assert.deepEqual(whyNotKept({ missing: opened.missing, served: true }), [
    'Kept, but could not be read when the analysis was opened: out/alleles.tsv.gz (the file could not be read). It is still part of the analysis; open it again to try once more.',
    'Kept once, and no longer in the folder of the server: gone.tsv (4 B). Add it again, or run the step that wrote it.',
  ]);
});

test('two pages that keep one analysis do not mix it: the second is told and writes nothing', async () => {
  const folder = new MemoryFolder();
  const blob = (text) => new Blob([text]);
  const id = newId();
  const table = (text, added) => [{ path: 'exact.tsv', blob: blob(text), from: 'exact', added, copied: true }];
  await new Kept(folder).save(id, { name: 'plate', minimum: 5 }, table('table of 5', 1));
  // Two tabs open it.
  const [a, b] = [new Kept(folder), new Kept(folder)];
  const [fromA, fromB] = [await a.open(id), await b.open(id)];
  await a.save(id, { ...fromA.about, minimum: 10 }, table('table of A (10)', 2));
  await assert.rejects(b.save(id, { ...fromB.about, minimum: 3 }, table('table of B (3)', 2)), (error) => error instanceof ChangedElsewhere && !error.deleted
    && error.message === 'it was changed in another tab or browser after it was opened here, and nothing was written, so that neither overwrites the other');
  const kept = await new Kept(folder).open(id);
  assert.equal(kept.about.minimum, 10);
  assert.equal(await kept.files[0].blob.text(), 'table of A (10)');
  // The page that wrote last goes on keeping it.
  await a.save(id, { ...fromA.about, minimum: 11 }, table('table of A (11)', 3));
  assert.equal((await new Kept(folder).open(id)).about.minimum, 11);
  // Deleted by one, the other is told when it keeps.
  const opened = await b.open(id);
  await a.remove(id);
  await assert.rejects(b.save(id, opened.about, table('table of B', 4)), (error) => error instanceof ChangedElsewhere && error.deleted);
  assert.equal(await new Kept(folder).open(id), null);
  // Kept as a new analysis, it is written whole.
  const other = newId();
  await b.save(other, opened.about, table('table of B', 4));
  assert.equal(await (await new Kept(folder).open(other)).files[0].blob.text(), 'table of B');
});

test('the page says why a file of an analysis is not kept', () => {
  const files = (...paths) => paths.map(([path, from, size, why]) => ({ path, from, size, why, copied: why === 'unread' || why === 'gone' }));
  const by = ['you', 'example'];
  assert.deepEqual(whyNotKept({ missing: files(['reads.fastq.gz', 'you', 3 * 1024 ** 3, 'large'], ['merged.fastq.gz', 'merge', 600 * 1024 ** 2, 'large']), served: true, addedByHand: by }), [
    'Not kept, because larger than 500 MB: reads.fastq.gz (3.0 GB). It is still on your disk; add it again to run a step that reads it.',
    'Not kept, because larger than 500 MB: merged.fastq.gz (600 MB). Run the step that wrote it again to have it here.',
  ]);
  assert.equal(LARGEST_COPIED, 200 * 1024 * 1024);
  assert.deepEqual(whyNotKept({ missing: files(['a b.fastq', 'you', 300 * 1024 ** 2, 'large'], ['c.fastq', 'you', 250 * 1024 ** 2, 'large']), addedByHand: by }), [
    'Not kept, because larger than 200 MB: a b.fastq (300 MB), c.fastq (250 MB). They are still on your disk; add them again to run a step that reads them.',
  ]);
  const unkept = [{ path: '名'.repeat(3), from: 'you', blob: { size: 10 }, copied: false, why: 'name' }, { path: 'big.fastq', from: 'you', blob: { size: 501 * 1024 ** 2 }, copied: false, why: 'large' }];
  assert.deepEqual(whyNotKept({ unkept, served: true, addedByHand: by }), [
    'Not kept, because larger than 500 MB: big.fastq (501 MB). It is on this page until it is closed.',
    'Not kept, because the folder of the server takes no file of its name: 名名名 (10 B). It is on this page until it is closed.',
  ]);
  assert.deepEqual(whyNotKept({ missing: files(['名名名', 'you', 10, 'name']), addedByHand: by }), [
    'Not kept, because this browser takes no file of its name: 名名名 (10 B). Rename it and add it again, or run the step that wrote it with another name.',
  ]);
  assert.deepEqual(whyNotKept({}), []);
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
  const merged = await run(fs, 'fasta', 'merge', 'a.fasta', 'b.fasta', 'folder/all.fasta', '--no-log');
  // The folder does not exist: the program says so, nothing crashes.
  assert.notEqual(merged.code, null);
  const again = await run(fs, 'fasta', 'merge', 'a.fasta', 'b.fasta', 'all.fasta', '--no-log');
  assert.equal(again.code, 0, again.messages);
  const text = new TextDecoder().decode(fs.files.get('all.fasta').bytes());
  assert.match(text, />x\*01/);
  assert.match(text, />y\*01/);
  // The record of the run lies beside the result.
  assert.deepEqual(fs.entries('').map((entry) => entry.name), ['a.fasta', 'all.fasta', 'all.fasta.run.tsv', 'b.fasta']);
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

  // A value that begins with a minus is joined to its option, the option
  // once for each value; a star is quoted, as a shell would take it for a
  // pattern of file names.
  const exclude = findCommand(spec, 'table exclude');
  const of = (long) => exclude.arguments.find((a) => a.long === long).id;
  const line = commandLine(exclude, { input: 'alleles.tsv', output: 'kept.tsv', [of('donors')]: '-5 D2', [of('alleles')]: 'IGHV1-2*02 IGHV3-30*18' });
  assert.equal(typed(line.args), "immunediscover table exclude alleles.tsv kept.tsv --donors=-5 --donors=D2 --alleles 'IGHV1-2*02' 'IGHV3-30*18'");
  // A file whose name begins with a minus comes after `--`, behind the options.
  assert.deepEqual(commandLine(exclude, { input: '-alleles.tsv', output: 'kept.tsv', [of('donors')]: 'D2' }).args, ['table', 'exclude', '--donors', 'D2', '--', '-alleles.tsv', 'kept.tsv']);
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

test('an allele of a FASTA file is named as the program names it', async () => {
  // The same cases as `an_allele_is_named_by_the_field_that_is_its_name`.
  for (const [header, name] of [
    ['IGHV1-18*01', 'IGHV1-18*01'],
    ['IGHV1-18*01 a note', 'IGHV1-18*01'],
    ['M99641|IGHV1-18*01|Homo sapiens|F|V-REGION|188..483|296 nt|1| | | | |296+0=296| | |', 'IGHV1-18*01'],
    ['IGHV1-18*01|Homo sapiens|F', 'IGHV1-18*01'],
    ['X1|IGHD3-3*01_S1234|x rest', 'IGHD3-3*01_S1234'],
    ['gi|12345|gb|M99641.1| a note', 'gi|12345|gb|M99641.1|'],
    ['A|*01|B', 'A|*01|B'],
    ['A|IGHV1*|B', 'A|IGHV1*|B'],
    ['', ''],
  ]) {
    assert.equal(alleleNameOf(header), name, header);
  }
  const read = await readFasta(new Blob(['>M99641|IGHV1-18*01|Homo sapiens|F|\nacgt\nAC\n>IGHV1-2*02 note\nGG\n']));
  assert.deepEqual([...read], [['IGHV1-18*01', 'ACGTAC'], ['IGHV1-2*02', 'GG']]);
});

test('a sequence is new when the table says it is not in the database', () => {
  // With differences from the database, or named otherwise than its
  // nearest allele; how the name is made says nothing.
  assert.equal(isNew({ allele_name: 'IGHV1-2*01_S5145', nearest_allele: 'IGHV1-2*01', db_distance: '1' }), true);
  assert.equal(isNew({ allele_name: 'IGHV3-2*01_S4821', nearest_allele: 'IGHV3-2*01_S4821', db_distance: '0' }), false);
  // The database has an N where this sequence has a base: no difference,
  // and still not the allele of the database.
  assert.equal(isNew({ allele_name: 'IGHV1-2*05_S0417', nearest_allele: 'IGHV1-2*05', db_distance: '0' }), true);
  // A table of `search exact`: every row is an allele of the database.
  assert.equal(isNew({ allele_name: 'IGHV3-2*01_S4821' }), false);
  assert.equal(isNew({ allele_name: 'IGHV1-2*01' }), false);
  // Without the column (--no-evidence): named differently from its nearest allele.
  assert.equal(isNew({ allele_name: 'IGHV3-2*01_S0007', nearest_allele: 'IGHV3-2*01_S4821', db_distance: '' }), true);
  assert.equal(isNew({ allele_name: 'IGHV3-2*01_S4821', nearest_allele: 'IGHV3-2*01_S4821', db_distance: '' }), false);
});

test('the differences the program wrote are read, and the two sequences laid one above the other', async () => {
  const one = laidBeside('ACGTACGTAC', '5A>T');
  assert.equal(one.distance, 1);
  assert.deepEqual(one.differences.map(described), ['position 5: A to T']);
  assert.equal(one.reference, 'ACGTACGTAC');
  assert.equal(one.other, 'ACGTTCGTAC');
  const longer = laidBeside('ACGTACGTAC', '5_6insGGG');
  assert.equal(longer.reference, 'ACGTA---CGTAC');
  assert.equal(longer.other, 'ACGTAGGGCGTAC');
  assert.equal(longer.distance, 3);
  assert.deepEqual(longer.differences.map(described), ['after position 5: GGG (3 bases) added']);
  const shorter = laidBeside('ACGTACGTAC', '5delA');
  assert.equal(shorter.other, 'ACGT-CGTAC');
  assert.deepEqual(shorter.differences.map((d) => [d.kind, d.from, d.column]), [['deletion', 'A', 4]]);
  const several = laidBeside('ACGTACGTAC', '0_1insTT;2C>G;7_8delGT');
  assert.equal(several.reference, '--ACGTACGTAC');
  assert.equal(several.other, 'TTAGGTAC--AC');
  assert.equal(several.distance, 5);
  assert.deepEqual(several.differences.map(described), ['after position 0: TT (2 bases) added', 'position 2: C to G', 'positions 7 to 8: GT (2 bases) are missing']);
  // No differences: the same sequence. No column: nothing to read.
  assert.deepEqual(laidBeside('ACGT', '').differences, []);
  assert.equal(laidBeside('ACGT', '').other, 'ACGT');
  assert.deepEqual(differencesIn(undefined), []);
  // A cell that is not written as the program writes it, or that was
  // written for another allele, is not drawn.
  assert.equal(differencesIn('5A-T'), null);
  assert.equal(differencesIn('5_7delA'), null);
  assert.equal(laidBeside('ACGTACGTAC', '5C>T'), null);
  assert.equal(laidBeside('ACGT', '9A>T'), null);
  // A found allele is named after the allele before its underscore.
  assert.equal(namedAfter('IGHV1-2*01_S5145'), 'IGHV1-2*01');
  assert.equal(namedAfter('IGHV1-2*01'), 'IGHV1-2*01');
});

test('the regions of the alleles are read from the table the program writes', async () => {
  const fs = await exampleFiles();
  const done = await run(fs, 'fasta', 'regions', 'IGHV.fasta', 'regions.tsv');
  assert.equal(done.code, 0, done.messages);
  const read = regionsRead(await table(fs, 'regions.tsv'));
  assert.equal(read.size, 561);
  const placed = regionsFor('IGHV1-69*02', read);
  assert.equal(placed.by, 'IGHV1-69*02');
  assert.deepEqual(placed.regions.map((region) => [region.name, region.cdr, region.from, region.to]), [
    ['FR1', false, 1, 66], ['CDR1', true, 67, 105], ['FR2', false, 106, 147], ['CDR2', true, 148, 177], ['FR3', false, 178, 288], ['CDR3', true, 289, 296],
  ]);
  assert.equal(regionAt(placed.regions, 150).name, 'CDR2');
  assert.equal(regionAt(placed.regions, 106).name, 'FR2');
  assert.equal(regionAt(null, 150), null);
  // An allele whose second cysteine is changed takes the regions of a sister allele of the same length.
  const borrowed = regionsFor('IGHV1-3*01_S8894', read);
  assert.equal(borrowed.by, 'IGHV1-3*01');
  assert.deepEqual(borrowed.regions, regionsFor('IGHV1-3*01', read).regions);
  // An allele with a shifted reading frame is not marked, though regions are known for its kind of chain.
  assert.equal(regionsFor('IGHV3-20*04_S0679', read), null);
  assert.equal(chainKnown('IGHV3-20*04_S0679', read), true);
  // An allele the table does not have, and no table at all.
  assert.equal(regionsFor('IGKV1-39*01', read), null);
  assert.equal(chainKnown('IGKV1-39*01', read), false);
  assert.equal(regionsFor('IGHV1-69*02', null), null);

  // What changed bases do to the protein of such an allele, in codons
  // counted from its first base: CAG GTC CAG ... and two bases behind
  // the last whole codon.
  const database = await readFasta(new Blob([await readFile(new URL('db/kiarva/IGHV.fasta', here))]));
  const sequence = database.get('IGHV1-69*02');
  assert.equal(sequence.slice(0, 9), 'CAGGTCCAG');
  assert.equal(sequence.length, 296);
  const last = sequence[295];
  const other = last === 'A' ? 'C' : 'A';
  assert.deepEqual(proteinCells(laidBeside(sequence, `5T>A;6C>A;296${last}>${other}`)), [
    { rows: 2, text: 'Val to Glu', codons: 'GTC to GAA' },
    null,
    { rows: 1, text: 'changes no amino acid: it lies in the last bases, which are no whole codon', codons: null },
  ]);
});

test('wells have their place on the plate', () => {
  assert.deepEqual(placeOf(1), { plate: 0, row: 0, column: 0, name: 'A1' });
  assert.equal(placeOf(12).name, 'A12');
  assert.equal(placeOf(13).name, 'B1');
  assert.equal(placeOf(96).name, 'H12');
  assert.deepEqual(placeOf(97), { plate: 1, row: 0, column: 0, name: 'A1' });
  assert.equal(sizeOf(486748), '475 KB');
});

test('files are listed by where they come from', () => {
  const commands = { demultiplex: 'preprocess demultiplex', alleles: 'discover alleles', exact: 'search exact' };
  const of = { commandOf: (from) => commands[from] ?? from.slice(4), nameOf: (from) => ({ demultiplex: 'Split reads into donors', alleles: 'Find new alleles', exact: 'Count known alleles' })[from] ?? from.slice(4) };
  const files = [
    { path: 'plate.fastq.gz', from: 'you', added: 1 },
    { path: 'IGHV.fasta', from: 'example', added: 2 },
    { path: 'reads-by-donor.tsv.gz', from: 'demultiplex', added: 3 },
    { path: 'reads-by-donor.tsv.wells.tsv', from: 'demultiplex', added: 4 },
    { path: 'immunediscover.log', from: 'log', added: 9 },
    { path: 'alleles.tsv.gz', from: 'alleles', added: 6 },
    { path: 'known-alleles.tsv.gz', from: 'exact', added: 5 },
    { path: 'merged.fastq.gz', from: 'cmd:preprocess merge-pairs', added: 7 },
    { path: 'nearest.tsv.gz', from: 'cmd:search nearest', added: 8 },
  ];
  const groups = groupFiles(files, of);
  assert.deepEqual(groups.map((group) => [group.id, group.parts.map((part) => [part.title, part.files.map((file) => file.path)])]), [
    ['added', [[null, ['plate.fastq.gz', 'IGHV.fasta']]]],
    ['prepared', [['Split reads into donors', ['reads-by-donor.tsv.gz', 'reads-by-donor.tsv.wells.tsv']], ['preprocess merge-pairs', ['merged.fastq.gz']]]],
    ['results', [['Count known alleles', ['known-alleles.tsv.gz']], ['Find new alleles', ['alleles.tsv.gz']], ['search nearest', ['nearest.tsv.gz']]]],
    ['log', [[null, ['immunediscover.log']]]],
  ]);
  // Groups without files are left out.
  assert.deepEqual(groupFiles(files.slice(0, 2), of).map((group) => group.id), ['added']);
  assert.deepEqual(groupFiles([], of), []);

  // Folded until they are opened: every group but the files that were added,
  // and within a group the files of a step, unless it is the only step there.
  const folds = new Map();
  const [added, prepared, results, log] = groups;
  assert.deepEqual(groups.map((group) => isUnfolded(folds, group)), [true, false, false, false]);
  assert.deepEqual(prepared.parts.map((part) => isUnfolded(folds, prepared, part)), [false, false]);
  assert.deepEqual(log.parts.map((part) => isUnfolded(folds, log, part)), [true]);
  // What was folded or unfolded by hand stays so.
  folds.set(foldKey(added), false);
  folds.set(foldKey(results), true);
  folds.set(foldKey(results, results.parts[1]), true);
  assert.deepEqual(groups.map((group) => isUnfolded(folds, group)), [false, false, true, false]);
  assert.deepEqual(results.parts.map((part) => isUnfolded(folds, results, part)), [false, true, false]);
  assert.equal(foldKey(results, results.parts[1]), 'results/alleles');

  // A file is found by words of its name, whatever their case; the groups and steps without one are left out.
  const found = (query) => findFiles(groups, query).map((group) => [group.id, group.parts.map((part) => [part.title, part.files.map((file) => file.path)])]);
  assert.deepEqual(found('ALLELES'), [['results', [['Count known alleles', ['known-alleles.tsv.gz']], ['Find new alleles', ['alleles.tsv.gz']]]]]);
  assert.deepEqual(found('  donor wells '), [['prepared', [['Split reads into donors', ['reads-by-donor.tsv.wells.tsv']]]]]);
  assert.deepEqual(found('fast'), [['added', [[null, ['plate.fastq.gz', 'IGHV.fasta']]]], ['prepared', [['preprocess merge-pairs', ['merged.fastq.gz']]]]]);
  assert.deepEqual(found('no such file'), []);
  assert.equal(findFiles(groups, '   '), groups);
  assert.ok(MANY_FILES > 3);
});

test('an analysis begins at the step its files are for and opens on the last step that ran', () => {
  const none = () => false;
  // Nothing on the page: the first step.
  assert.equal(stepToBegin(STEPS, none, none), 'merge');
  // The two files of a paired-end run: they are merged first, whatever else is there.
  assert.equal(stepToBegin(STEPS, none, (id) => ['merge', 'genotype'].includes(id)), 'merge');
  // Merged reads and their index sheet: the pairs need no merging.
  assert.equal(stepToBegin(STEPS, none, (id) => id === 'demultiplex'), 'demultiplex');
  // A table of alleles alone: the first step that reads one.
  assert.equal(stepToBegin(STEPS, none, (id) => ['chimera', 'genotype', 'haplotypes'].includes(id)), 'chimera');
  // What has run is not begun again.
  const ran = (...ids) => (id) => ids.includes(id);
  assert.equal(stepToBegin(STEPS, ran('merge', 'demultiplex'), (id) => ['merge', 'demultiplex', 'exact', 'alleles'].includes(id)), 'exact');
  assert.equal(stepToBegin(STEPS, ran('merge'), none), 'demultiplex');
  assert.equal(stepToBegin(STEPS, () => true, none), STEPS.at(-1).id);

  // An analysis that is opened shows the last step, in the usual order, that ran to its end.
  assert.equal(lastDone(STEPS, none), null);
  assert.equal(lastDone(STEPS, ran('demultiplex')), 'demultiplex');
  assert.equal(lastDone(STEPS, ran('genotype', 'merge', 'exact')), 'genotype');

  // The known alleles that were counted go on to the steps that read alleles, after the new ones.
  const from = (id, input) => stepById(id).inputs[input].from;
  assert.deepEqual(from('chimera', 'input'), ['alleles', 'exact']);
  assert.deepEqual(from('genome', 'tsv'), ['chimera', 'alleles', 'exact']);
  assert.equal(from('genotype', 'input').at(-1), 'exact');
  assert.equal(from('haplotypes', 'input').at(-1), 'exact');
});

test('the files of a step the page no longer has stay listed with a kept analysis', () => {
  // As the page names what a file came from.
  const of = {
    nameOf: (from) => (from.startsWith('cmd:') ? from.slice(4) : stepNameOf(from)),
    commandOf: (from) => (from.startsWith('cmd:') ? from.slice(4) : stepCommandOf(from)),
  };
  assert.equal(stepNameOf('alleles'), 'Find new alleles');
  assert.equal(stepCommandOf('alleles'), 'discover alleles');
  assert.equal(stepNameOf('together'), GONE);
  assert.equal(stepCommandOf('together'), null);
  const groups = groupFiles([
    { path: 'alleles.tsv.gz', from: 'alleles', added: 1 },
    { path: 'carried-together.tsv', from: 'together', added: 2 },
    { path: 'carried-together.tsv.log', from: 'together', added: 3 },
    { path: 'haplotypes.tsv', from: 'haplotypes', added: 4 },
  ], of);
  assert.deepEqual(groups.map((group) => [group.id, group.parts.map((part) => [part.title, part.files.map((file) => file.path)])]), [
    ['results', [['Find new alleles', ['alleles.tsv.gz']], [GONE, ['carried-together.tsv', 'carried-together.tsv.log']], ['Haplotypes', ['haplotypes.tsv']]]],
  ]);
});

test('several files become one .zip', async () => {
  assert.equal(await crc32(new Blob(['hello'])), 0x3610a686);
  assert.equal(await crc32(new Blob([])), 0);
  const files = [{ name: 'alleles.tsv', blob: new Blob(['donor\tallele_name\n']) }, { name: 'läufe/pairs.tsv', blob: new Blob(['hello']) }];
  const zip = new Uint8Array(await (await zipOf(files, new Date(2026, 11, 1, 16, 30, 10))).arrayBuffer());
  const view = new DataView(zip.buffer);
  const text = (from, length) => new TextDecoder().decode(zip.subarray(from, from + length));
  // The first file: its header, its name, its bytes as they are.
  assert.equal(view.getUint32(0, true), 0x04034b50);
  assert.equal(view.getUint16(8, true), 0, 'stored, not compressed');
  assert.equal(view.getUint32(18, true), 18);
  assert.equal(text(30, 11), 'alleles.tsv');
  assert.equal(text(41, 18), 'donor\tallele_name\n');
  // The end: two files, and where their list starts.
  const end = zip.length - 22;
  assert.equal(view.getUint32(end, true), 0x06054b50);
  assert.equal(view.getUint16(end + 10, true), 2);
  const list = view.getUint32(end + 16, true);
  assert.equal(view.getUint32(list, true), 0x02014b50);
  // The second entry of the list names the second file and its checksum.
  const second = list + 46 + 11;
  assert.equal(view.getUint32(second + 16, true), 0x3610a686);
  assert.equal(view.getUint32(second + 42, true), 30 + 11 + 18, 'where the second file starts');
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
  // Every D gene of the example counts once, not once for every donor.
  assert.equal(model.examples, 8);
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
  // Eight of eight genes have them, and so has the usual signal, which counts like
  // one gene more; a tenth of a gene is added for each of the four bases.
  assert.ok(Math.abs(shareOf(model, 'pre_heptamer', 6, 'G') - 9.1 / 9.4) < 1e-9);
  assert.ok(Math.abs(shareOf(model, 'post_heptamer', 0, 'C') - 9.1 / 9.4) < 1e-9);
  assert.ok(information(model.signals.get('post_heptamer')[0]) > 1.7);
  assert.equal(shareOf(model, 'pre_heptamer', 0, 'N'), null);
  // Of all lengths that are tried, those between the shortest and the longest known gene.
  const lengths = knownLengths(model.lengths);
  assert.deepEqual([lengths.from, lengths.to, lengths.entries.length, model.lengths.length], [17, 31, 15, 61]);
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
  assert.deepEqual(signalDifferences(fresh[0].flanks, nearest.flanks), { differing: 0, of: 56 });
  assert.ok(signalDifferences(fresh[0].flanks, unusual.flanks).differing > 6);
  assert.equal(signalPositions(model), 56);
  // With a spacer of 23 bases on one side there are 11 more.
  const longer = { ...nearest.flanks, post_spacer: 'A'.repeat(23) };
  assert.deepEqual(signalDifferences(longer, longer), { differing: 0, of: 67 });
  assert.equal(signalPositions({ signals: new Map(model.signals).set('post_spacer', Array(23).fill([1, 0, 0, 0])) }), 67);
  const beside = besideKnown(laidBeside(nearest.sequence, fresh[0].differences));
  assert.deepEqual(beside.filter((run) => run.differs).map((run) => [run.known, run.bases, run.missing]), [['G', 'T', false]]);
  assert.equal(beside.map((run) => run.bases).join(''), fresh[0].sequence);
  // A base the sequence lacks, and one it has more, are told apart.
  assert.deepEqual(besideKnown(laidBeside('ACGTAC', '3delG')).filter((run) => run.differs), [{ bases: 'G', differs: true, missing: true, known: 'G' }]);
  assert.deepEqual(besideKnown(laidBeside('ACTAC', '2_3insG')).filter((run) => run.differs), [{ bases: 'G', differs: true, missing: false, known: null }]);
  // Its signals fit far better than random bases, as those of the known
  // genes do, and there is no doubt about where it lies.
  assert.ok(fresh[0].signals > 5, String(fresh[0].signals));
  assert.ok(found.every((entry) => entry.signals > 5));
  assert.ok(fresh[0].doubt > 0 && fresh[0].doubt < 1e-6, String(fresh[0].doubt));
});

test('a chimera is laid between the two sequences it could be joined from, as the table says', () => {
  // ACGTACGTAC joined to ATGTACGTTC: the two differ at bases 2 and 9. The
  // program wrote that it is like the first up to base 8 and like the
  // second from base 3 on, and where it differs from each.
  const entry = { sequence: 'ACGTACGTTC', overlapFirst: 3, overlapLast: 8, startDifferences: '9A>T', endDifferences: '2T>C' };
  assert.deepEqual(joinOf(entry), { length: 10, lastOfStart: 2, firstOfEnd: 9, overlap: 6 });
  const laid = between(entry);
  assert.deepEqual(laid.telling, [
    { position: 2, start: 'C', end: 'T', here: 'C', like: 'start' },
    { position: 9, start: 'A', end: 'T', here: 'T', like: 'end' },
  ]);
  assert.deepEqual([laid.fromStart, laid.fromEnd], [[9], [2]]);
  // A base that neither has is told as such; one where the two are alike
  // and the sequence is not tells nothing about the join.
  const odd = between({ sequence: 'ACGTGCGGTC', startDifferences: '5A>G;8T>G;9A>T', endDifferences: '2T>C;5C>G;8T>G' });
  assert.deepEqual(odd.telling.map((place) => [place.position, place.like]), [[2, 'start'], [5, 'neither'], [9, 'end']]);
  // Two parts that only touch: the join lies between two bases.
  assert.deepEqual(joinOf({ sequence: 'AAAATTTT', overlapFirst: 5, overlapLast: 4 }), { length: 8, lastOfStart: 4, firstOfEnd: 5, overlap: 0 });
  // Of different lengths: the join is known, base by base they are not laid.
  const longer = { sequence: 'AAAACCCCGGGG', overlapFirst: 5, overlapLast: 8, startDifferences: '9T>G;10T>G;11T>G;12T>G;13_14delAA', endDifferences: '0_1insAA;1T>A;2T>A' };
  assert.deepEqual(joinOf(longer), { length: 12, lastOfStart: 4, firstOfEnd: 9, overlap: 4 });
  assert.equal(between(longer), null);
  // A table without these columns gives no join.
  assert.equal(joinOf({ sequence: 'ACGT', overlapFirst: undefined, overlapLast: undefined }), null);
  assert.equal(between({ sequence: 'ACGT' }), null);
});

test('the answers of the chimera step are read once per sequence, with its donors', () => {
  const row = (donor, well, name, sequence, count, answer, here, more = {}) => ({
    donor, well: String(well), allele_name: name, sequence, count: String(count), chimera: answer, chimera_in_donor: here,
    chimera_reason: 'why', chimera_start: '', chimera_end: '', chimera_overlap: '', chimera_donors: '0', chimera_other_donors: '2', chimera_parent_ratio: '', ...more,
  });
  const joined = { chimera_start: 'A*01', chimera_end: 'A*02', chimera_overlap: '6', chimera_overlap_first: '2', chimera_overlap_last: '7', chimera_start_differences: '4T>A', chimera_end_differences: '1T>A', chimera_donors: '2', chimera_other_donors: '0', chimera_parent_ratio: '0.04', chimera_probability: '0.9871' };
  const judged = judgedOf([
    row('D1', 1, 'A*01', 'ACGT', 300, 'no', 'no'),
    row('D1', 1, 'A*01_S1', 'ACGA', 12, 'yes', 'yes', joined),
    row('D2', 2, 'A*01', 'ACGT', 280, 'no', 'no'),
    row('D2', 2, 'A*01_S1', 'ACGA', 11, 'yes', 'yes', joined),
  ], (record) => record.allele_name.includes('_S'));
  assert.equal(judged.length, 2);
  const [known, fresh] = judged;
  assert.deepEqual([known.name, known.answer, known.start, known.isNew, known.rows.length], ['A*01', 'no', null, false, 2]);
  assert.deepEqual([fresh.name, fresh.answer, fresh.start, fresh.end, fresh.overlap, fresh.donors, fresh.otherDonors, fresh.ratio, fresh.probability, fresh.isNew], ['A*01_S1', 'yes', 'A*01', 'A*02', 6, 2, 0, 0.04, 0.9871, true]);
  assert.deepEqual([fresh.overlapFirst, fresh.overlapLast, fresh.startDifferences, fresh.endDifferences], [2, 7, '4T>A', '1T>A']);
  assert.deepEqual([known.overlapFirst, known.overlapLast], [undefined, undefined]);
  // A sequence that is never a join has no probability.
  assert.equal(known.probability, null);
  // The error rate of the plate is shown only when the step was asked for it.
  assert.deepEqual(errorRateOf({ columns: ['donor'], rows: [['D1']] }), { asked: false, rate: null });
  assert.deepEqual(errorRateOf({ columns: ['donor', 'chimera_error_rate'], rows: [['D1', '0.0042'], ['D2', '0.0042']] }), { asked: true, rate: 0.0042 });
  assert.deepEqual(errorRateOf({ columns: ['donor', 'chimera_error_rate'], rows: [['D1', '']] }), { asked: true, rate: null });
  assert.deepEqual(fresh.rows, [{ donor: 'D1', well: 1, reads: 12, here: 'yes' }, { donor: 'D2', well: 2, reads: 11, here: 'yes' }]);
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
  const byKey = (read) => new Map(records(read, ['donor', 'allele_name', 'count', 'absorbed_reads', 'db_distance']).map((row) => [`${row.donor} ${row.allele_name}`, row]));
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
  assert.deepEqual(whole.columns, ['well', 'donor', 'name', 'genomic_sequence', 'expected_errors']);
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
    const rows = await rowsFrom(blob, starts, place, 5, whole.columns);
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

  // Only a file of the kind an input reads is suggested for it. Reads
  // named after the gene are no alleles: the page keeps its own.
  const run = ['PH-1-IGHV_S1_L001_R1_001.fastq.gz', 'PH-1-IGHV_S1_L001_R2_001.fastq.gz'];
  assert.equal(suggestionFor(v, withOwn(...run)).path, 'KIARVA-1.0.0-human-IGHV.fasta');
  assert.equal(suggestionFor(d, withOwn('IGHD-plate.fastq.gz')).path, 'KIARVA-1.0.0-human-IGHD.fasta');
  // A FASTA of alleles is no table of alleles per donor, and a table is no file of reads.
  const inputOf = (step, id) => stepById(step).inputs[id];
  assert.equal(suggestionFor(inputOf('genotype', 'input'), withOwn('new-alleles.fasta')), null);
  assert.equal(suggestionFor(inputOf('genotype', 'input'), withOwn('new-alleles.fasta', 'alleles-per-donor.tsv.gz')).path, 'alleles-per-donor.tsv.gz');
  assert.equal(suggestionFor(inputOf('demultiplex', 'reads'), withOwn('reads.tsv')), null);
  assert.equal(suggestionFor(inputOf('demultiplex', 'indices'), withOwn('indices.fastq.gz', 'indices.tsv')).path, 'indices.tsv');
  // The two files of a paired-end run are for "Merge read pairs"; the
  // reads of the plate are what that step writes, or a file that is no half of a pair.
  assert.equal(suggestionFor(inputOf('merge', 'forward'), withOwn(...run)).path, run[0]);
  assert.equal(suggestionFor(inputOf('merge', 'reverse'), withOwn(...run)).path, run[1]);
  assert.equal(suggestionFor(inputOf('demultiplex', 'reads'), withOwn(...run)), null);
  assert.equal(suggestionFor(inputOf('demultiplex', 'reads'), withOwn(...run, 'plate.fastq.gz')).path, 'plate.fastq.gz');
  // The known alleles follow the genes a step is set to work on.
  const forGene = (gene) => stepById('alleles').inputs.fasta.byGene(gene);
  assert.equal(suggestionFor(forGene('V'), builtIn).path, 'KIARVA-1.0.0-human-IGHV.fasta');
  assert.equal(suggestionFor(forGene('D'), builtIn).path, 'KIARVA-1.0.0-human-IGHD.fasta');
  assert.equal(suggestionFor(forGene('J'), builtIn).path, 'KIARVA-1.0.0-human-IGHJ.fasta');
  assert.equal(suggestionFor(forGene(undefined), builtIn).path, 'KIARVA-1.0.0-human-IGHV.fasta');
  // Your own alleles of those genes come first; those of other genes are not taken.
  assert.equal(suggestionFor(forGene('J'), withOwn('IGHV.fasta', 'TRBJ.fasta')).path, 'TRBJ.fasta');
  assert.equal(suggestionFor(forGene('J'), withOwn('IGHV.fasta')).path, 'KIARVA-1.0.0-human-IGHJ.fasta');
  assert.ok(stepById('exact').inputs.fasta.byGene);
  // Every input that has a suggestion says which kinds of file it reads.
  for (const step of STEPS) for (const [id, input] of Object.entries(step.inputs)) assert.ok(input.kinds || id === 'genome', `${step.id} ${id}`);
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
  // It is a sheet the page reads back: every row is named after its
  // place, and none is a well in use until it is given its indices.
  const rows = sheetRows(text);
  assert.equal(rows.length, 96);
  rows.forEach((row, at) => assert.deepEqual(row, { forward: '', reverse: '', donor: placeOf(at + 1).name }));
  const model = new PlateModel();
  assert.equal(model.addIndexSheet(rows), null);
  assert.equal(model.wells.size, 0);
  const input = stepById('demultiplex').inputs.indices;
  assert.equal(input.template.text(), text);
});

/** The index sheet of a plate whose wells are told apart by one forward index per column and one reverse index per row. */
function sharedIndexPlate() {
  const forward = ['AAAAAAAA', 'CCCCCCCC', 'GGGGGGGG', 'TTTTTTTT', 'ACACACAC', 'CACACACA', 'AGAGAGAG', 'GAGAGAGA', 'ATATATAT', 'TATATATA', 'CGCGCGCG', 'GCGCGCGC'];
  const reverse = ['AACCGGTT', 'TTGGCCAA', 'ACGTACGT', 'TGCATGCA', 'AAGGAAGG', 'CCTTCCTT', 'GGAAGGAA', 'TTCCTTCC'];
  const rows = [];
  for (let row = 0; row < 8; row++) for (let column = 0; column < 12; column++) rows.push([forward[column], reverse[row], `d${row * 12 + column + 1}`]);
  return `${[SHEET_COLUMNS, ...rows].map((row) => row.join('\t')).join('\n')}\n`;
}

test('the plate keeps the two indices of every well, from the sheet or from the table of the wells', () => {
  const sheet = sheetRows(sharedIndexPlate());
  const fromSheet = new PlateModel();
  assert.equal(fromSheet.addIndexSheet(sheet), null);
  assert.deepEqual([fromSheet.wells.get(14).forward, fromSheet.wells.get(14).reverse], ['CCCCCCCC', 'TTGGCCAA']);
  // The table of the wells that demultiplexing writes has them too.
  const fromCounts = new PlateModel();
  fromCounts.addReadCounts({ columns: ['well', 'donor', 'forward_index', 'reverse_index', 'count', 'mean_length', 'std_length'], rows: [['14', 'd14', 'CCCCCCCC', 'TTGGCCAA', '120', '300.0', '1.0']] });
  // A table of wells that says how the pairs of the merged reads differed gives the plate two more measures.
  const merged = new PlateModel();
  merged.addReadCounts({ columns: ['well', 'count', 'mean_length', 'expected_errors_median', 'overlap_mean', 'overlap_differences_mean', 'reads_with_overlap_differences'], rows: [['1', '200', '450.0', '0.31', '140.2', '1.25', '120'], ['2', '100', '450.0', '', '', '', '']] });
  const measure = (id, number) => availableMetrics(merged).find((metric) => metric.id === id).value(merged.wells.get(number));
  assert.deepEqual(['readErrors', 'overlapDifferences', 'differingReads'].map((id) => measure(id, 1)), [0.31, 1.25, 60]);
  assert.deepEqual(['readErrors', 'overlapDifferences', 'differingReads'].map((id) => measure(id, 2)), [null, null, null]);
  assert.deepEqual([fromCounts.wells.get(14).forward, fromCounts.wells.get(14).reverse, fromCounts.wells.get(14).reads], ['CCCCCCCC', 'TTGGCCAA', 120]);
  // A sheet that was not run here adds no well, and is believed only
  // where it names the donor the well holds.
  const later = new PlateModel();
  later.addAlleles('found', { columns: ['well', 'donor', 'gene', 'allele_name', 'count'], rows: [['14', 'd14', 'G', 'G*01', '9'], ['15', 'someone else', 'G', 'G*01', '9']] });
  later.addIndices(sheet);
  assert.equal(later.wells.size, 2);
  assert.equal(later.wells.get(14).forward, 'CCCCCCCC');
  assert.equal(later.wells.get(15).forward, undefined);
  assert.deepEqual(designOf(fromSheet), { wells: 96, known: 96, forwards: 12, reverses: 8, shared: true });
  assert.deepEqual(designOf(later), { wells: 2, known: 1, forwards: 1, reverses: 1, shared: false });
});

test('where reads could have come from is read from the cells of the table', () => {
  assert.deepEqual(tiesRead('31:reverse;44:forward+beside;7:forward+reverse+beside'), [
    { well: 31, sameForward: false, sameReverse: true, beside: false },
    { well: 44, sameForward: true, sameReverse: false, beside: true },
    { well: 7, sameForward: true, sameReverse: true, beside: true },
  ]);
  assert.deepEqual(tiesRead(''), []);
  assert.deepEqual(tiesRead(undefined), []);
  assert.deepEqual(nearestRead('31:4:6'), { well: 31, forward: 4, reverse: 6 });
  assert.equal(nearestRead(''), null);
});

test('a well with few reads of a sequence is tied to a well with many, as the program found', async () => {
  const model = new PlateModel();
  model.addIndexSheet(sheetRows(sharedIndexPlate()));
  // C7 (well 31) holds the sequence; so do, with few reads, C2 (same
  // reverse index), H7 (same forward index), D8 (beside it) and A1 (neither).
  const reads = new Map([[31, 2000], [26, 12], [91, 9], [44, 7], [1, 5], [60, 400]]);
  const sequence = 'ACGTACGTACGTACGTACGTACGTACGTACGT';
  const rows = [...reads].map(([well, count]) => [well, `d${well}`, 'A*01_S1', sequence, count]);
  rows.push([26, 'd26', 'G*01', 'TTTTACGTACGTACGTACGTACGTACGTCCCC', 300]);
  const fs = new FileSystem();
  const put = (name, text) => fs.put(name, new MemoryFile(new TextEncoder().encode(text)));
  put('alleles.tsv', ['well\tdonor\tallele_name\tsequence\tcount', ...rows.map((row) => row.join('\t'))].join('\n') + '\n');
  put('indices.tsv', sharedIndexPlate());
  const done = await run(fs, 'analyze', 'chimera', 'alleles.tsv', 'judged.tsv', '--indices', 'indices.tsv');
  assert.equal(done.code, 0, done.messages);
  const judged = records(await table(fs, 'judged.tsv.gz'), ['well', 'allele_name', 'plate_wells', 'plate_wells_with_more', 'plate_reads_could_come_from', 'plate_nearest_well_with_more']);
  const said = new Map(judged.filter((row) => row.allele_name === 'A*01_S1').map((row) => [Number(row.well), { withMore: row.plate_wells_with_more, cameFrom: row.plate_reads_could_come_from, nearest: row.plate_nearest_well_with_more }]));
  assert.equal(judged.find((row) => row.allele_name === 'A*01_S1').plate_wells, '6');

  const spread = spreadOf(model, (well) => reads.get(well) ?? null, { 'G*01': (well) => (well === 26 ? 300 : null) }, (well) => said.get(well));
  assert.equal(spread.said, true);
  assert.equal(spread.wells.length, 96);
  assert.deepEqual(spread.holders.map((well) => well.place.name), ['C7', 'E12', 'C2', 'H7', 'D8', 'A1']);
  const by = Object.fromEntries(spread.holders.map((well) => [well.place.name, well]));
  assert.equal(by.C7.kind, 'most');
  // E12 has a fifth of the reads of C7: C7 does not have much more.
  assert.equal(by.E12.kind, 'most');
  assert.equal(by.C2.kind, 'tied');
  assert.deepEqual(by.C2.ties.map((tie) => [tie.well.place.name, tie.sameForward, tie.sameReverse, tie.beside]), [['C7', false, true, false]]);
  assert.deepEqual(by.H7.ties.map((tie) => [tie.well.place.name, tie.sameForward, tie.sameReverse, tie.beside]), [['C7', true, false, false]]);
  assert.deepEqual(by.D8.ties.map((tie) => [tie.well.place.name, tie.sameForward, tie.sameReverse, tie.beside]), [['C7', false, false, true]]);
  // A1 shares nothing with C7 or E12, the two wells with ten times its reads.
  assert.equal(by.A1.kind, 'apart');
  assert.equal(said.get(1).withMore, '2');
  assert.equal(by.A1.ties.length, 0);
  assert.equal(by.A1.nearest.well.place.name, 'C7');
  assert.deepEqual([by.A1.nearest.forward, by.A1.nearest.reverse], [4, 6]);
  assert.equal(by.C2.beside['G*01'], 300);
  assert.equal(by.C7.beside['G*01'], 0);

  // A table without these columns: the wells are laid out, and nothing is said of them.
  const silent = spreadOf(model, (well) => reads.get(well) ?? null);
  assert.equal(silent.said, false);
  assert.deepEqual(silent.holders.map((well) => well.kind), [null, null, null, null, null, null]);
  // For marking wells beside the selected one: wells on different plates
  // are never beside each other, but can have the same index.
  const far = tieOf({ well: 1, place: placeOf(1), forward: 'AC', reverse: 'GT' }, { well: 98, place: placeOf(98), forward: 'AC', reverse: 'GG' });
  assert.deepEqual([far.beside, far.sameForward, far.sameReverse], [false, true, false]);
  assert.equal(tieOf({ well: 1, place: placeOf(1), forward: null, reverse: null }, { well: 2, place: placeOf(2), forward: null, reverse: null }).sameForward, false);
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
  const line = (value) => commandLine(command, { reads: 'reads.fastq', indices: 'sheet.tsv', output: 'out.tsv', [option.id]: value }).args.join(' ');
  assert.equal(line(undefined), 'preprocess demultiplex reads.fastq sheet.tsv out.tsv');
  assert.equal(line('auto'), 'preprocess demultiplex reads.fastq sheet.tsv out.tsv --forward-array-index auto');
  assert.equal(line('TTGACCA'), 'preprocess demultiplex reads.fastq sheet.tsv out.tsv --forward-array-index TTGACCA');

  // Further files of reads of the plate are chosen like the first, several at once.
  const more = command.arguments.find((argument) => argument.long === 'more-reads');
  assert.equal(roleOf(more), 'input');
  assert.equal(more.many, true);
  assert.equal(commandLine(command, { reads: 'a.fastq', indices: 'sheet.tsv', output: 'out.tsv', [more.id]: ['b.fastq', 'c.fastq'] }).args.join(' '),
    'preprocess demultiplex a.fastq sheet.tsv out.tsv --more-reads b.fastq c.fastq');

  // On the example plate, which has no array index, finding out gives
  // every read to its donor, and the table beside the result says so.
  const fs = await exampleFiles();
  const plain = await run(fs, 'preprocess', 'demultiplex', 'plate.fastq.gz', 'indices.tsv', 'plain.tsv');
  const auto = await run(fs, 'preprocess', 'demultiplex', 'plate.fastq.gz', 'indices.tsv', 'auto.tsv', '--forward-array-index', 'auto');
  assert.equal(auto.code, 0, auto.messages);
  assert.deepEqual((await wellsTableOf(fs, 'auto.tsv')).table.rows, (await wellsTableOf(fs, 'plain.tsv')).table.rows);
  // The table beside a result: the file of the run with the ending that says what it holds.
  const beside = (output, ending) => writtenBeside([...fs.files.keys()].filter((path) => path.startsWith(output)), ending);
  const found = arrayIndexOf(await table(fs, beside('auto.tsv', BESIDE.arrayIndices)));
  assert.deepEqual(found, { file: null, used: 'none', share: 1, others: [], more: [] });
  assert.equal(beside('plain.tsv', BESIDE.arrayIndices), null);
  // With an array index in the reads, the one most reads have is used.
  assert.deepEqual(arrayIndexOf({ columns: ['array_index', 'reads', 'share', 'used'], rows: [['TTGACCA', '900', '0.9', 'yes'], ['CCAGTTA', '100', '0.1', 'no'], ['none', '0', '0', 'no']] }),
    { file: null, used: 'TTGACCA', share: 0.9, others: [{ index: 'CCAGTTA', share: 0.1 }], more: [] });
  assert.equal(arrayIndexOf({ columns: [], rows: [] }), null);

  // Two files of reads of the plate go into one table, and the array
  // index is found out for each file. The second library holds the reads
  // of the plate under names of their own, as the program refuses two
  // reads under one name.
  const second = gunzipSync(await readFile(new URL('example/plate.fastq.gz', here))).toString('latin1')
    .split('\n').map((line, at) => (at % 4 === 0 && line.startsWith('@') ? `@second-${line.slice(1)}` : line)).join('\n');
  fs.put('second-library.fastq.gz', new MemoryFile(new Uint8Array(gzipSync(Buffer.from(second, 'latin1')))));
  const both = await run(fs, 'preprocess', 'demultiplex', 'plate.fastq.gz', 'indices.tsv', 'both.tsv', '--more-reads', 'second-library.fastq.gz', '--forward-array-index');
  assert.equal(both.code, 0, both.messages);
  const count = async (output) => records((await wellsTableOf(fs, output)).table, ['count']).reduce((sum, row) => sum + Number(row.count), 0);
  assert.equal(await count('both.tsv'), 2 * await count('plain.tsv'));
  const perFile = arrayIndexOf(await table(fs, beside('both.tsv', BESIDE.arrayIndices)));
  assert.deepEqual([perFile.file, perFile.used, perFile.more.map((one) => [one.file, one.used])], ['plate.fastq.gz', 'none', [['second-library.fastq.gz', 'none']]]);
});

test('the results are named after the plate', () => {
  assert.equal(resultName('', 'alleles.tsv'), 'alleles.tsv');
  assert.equal(resultName('plate7', 'alleles.tsv'), 'plate7-alleles.tsv');
  // What cannot stand in a file name becomes a hyphen.
  assert.equal(cleanName('  plate 7 / run:2 '), 'plate-7-run-2');
  assert.equal(resultName('plate 7', 'reads-by-donor.tsv'), 'plate-7-reads-by-donor.tsv');
  assert.equal(cleanName('../'), '');
  // Every step names its result, so every result can carry the name.
  assert.ok(STEPS.every((step) => Object.keys(step.results).length === 1));
});

test('ticked steps are run in the order of the pipeline, each taking what the one before wrote', () => {
  const chosen = new Set(['genome', 'alleles', 'demultiplex', 'chimera']);
  const order = orderOf(STEPS, chosen).map((step) => step.id);
  assert.deepEqual(order, ['demultiplex', 'alleles', 'chimera', 'genome']);
  const commandOf = (id) => findCommand(spec, stepById(id).command);
  const before = (id) => new Set(order.slice(0, order.indexOf(id)));
  const from = (id, argumentId, earlier = before(id)) => takenFrom(stepById(id), commandOf(id).arguments.find((argument) => argument.id === argumentId), earlier);

  // The first step takes its files from the page.
  assert.equal(from('demultiplex', 'reads'), null);
  assert.equal(from('demultiplex', 'indices'), null);
  // The later ones take the result of a ticked step before them, and their other files from the page.
  assert.equal(from('alleles', 'input'), 'demultiplex');
  assert.equal(from('alleles', 'fasta'), null);
  // The table of the chimera step holds the alleles with its columns added:
  // the genome step takes it when both are run, so the columns come together.
  assert.equal(from('genome', 'tsv'), 'chimera');
  assert.equal(from('genome', 'tsv', new Set(['demultiplex', 'alleles'])), 'alleles');
  // A step that is not ticked writes nothing for the run.
  assert.equal(from('alleles', 'input', new Set()), null);

  // What the command line lacks is either written by an earlier ticked step or still needed.
  const { missing } = commandLine(commandOf('alleles'), { output: 'alleles.tsv' });
  const needs = needsOf(stepById('alleles'), missing, before('alleles'));
  assert.deepEqual(needs.fromSteps.map((need) => [need.argument.id, need.from]), [['input', 'demultiplex']]);
  assert.deepEqual(needs.lacking.map((argument) => argument.id), ['fasta']);
  // Alone, the step needs both.
  assert.deepEqual(needsOf(stepById('alleles'), missing, new Set()).lacking.map((argument) => argument.id), ['input', 'fasta']);
});

test('the merged reads are summed up, and their qualities are read base by base', async () => {
  // What became of the pairs.
  const outcomes = outcomesOf({ columns: ['outcome', 'pairs', 'share'], rows: [['merged', '80', '0.8'], ['no overlap found', '5', '0.05'], ['reads differ too much', '15', '0.15']] });
  assert.deepEqual(outcomes, { pairs: 100, merged: 80, reasons: [{ outcome: 'reads differ too much', pairs: 15 }, { outcome: 'no overlap found', pairs: 5 }] });

  // The merged reads as a whole: means are weighed by the merged pairs of a length.
  const lengthColumns = ['merged_length', 'merged', 'not_merged_for_differences', 'overlap_mean', 'differences_mean', 'without_differences', 'expected_errors_mean', 'expected_errors_at_most_1'];
  const reads = mergedReadsOf({ columns: lengthColumns, rows: [['400', '10', '2', '200', '1', '4', '0.1', '10'], ['401', '30', '0', '199', '2', '10', '0.3', '29'], ['404', '0', '5', '', '', '0', '', '0'], ['409', '20', '5', '191', '3', '5', '0.5', '18']] });
  assert.deepEqual([reads.merged, reads.atMostOneError, reads.medianLength], [60, 57, 401]);
  assert.ok(Math.abs(reads.expectedErrors - (10 * 0.1 + 30 * 0.3 + 20 * 0.5) / 60) < 1e-12);
  assert.deepEqual(mergedReadsOf({ columns: lengthColumns, rows: [] }), { merged: 0, atMostOneError: 0, expectedErrors: null, medianLength: null });

  // The qualities along the read, and where most reads were read twice.
  const columns = ['position', 'reads', 'read_twice', 'quality_mean', 'quality_p10', 'quality_p25', 'quality_median', 'quality_p75', 'quality_p90', 'error_probability'];
  const profile = profileOf({ columns, rows: [['1', '100', '0', '37', '34', '36', '38', '38', '38', '0.0002'], ['2', '100', '80', '41', '40', '42', '42', '42', '42', '0.0006'], ['3', '100', '100', '42', '42', '42', '42', '42', '42', '0.0004'], ['4', '50', '10', '36', '30', '35', '37', '38', '38', '0.0003'], ['5', '0', '0', '', '', '', '', '', '', '']] });
  assert.equal(profile.length, 4);
  assert.deepEqual(profile.map((place) => place.readTwice), [0, 0.8, 1, 0.2]);
  assert.deepEqual([profile[1].p10, profile[1].median, profile[1].p90, profile[1].wrong], [40, 42, 42, 0.0006]);
  assert.deepEqual(overlapOf(profile), { from: 2, to: 3 });
  assert.equal(overlapOf(profile.slice(0, 1)), null);
  // A mean over places counts every read that has a base there.
  assert.ok(Math.abs(meanOver([profile[0], profile[3]], (place) => place.wrong) - (100 * 0.0002 + 50 * 0.0003) / 150) < 1e-15);
  assert.equal(meanOver([], (place) => place.wrong), null);

  // The program writes its tables beside the merged reads. Of the
  // hundred pairs that overlap, 69 agree at every base of the overlap,
  // 22 differ at one base, 8 at two and one at three: with a limit of 1
  // differing base, nine of them are left out. Ten more pairs fit on
  // each other within the limits on fewer than the 16 bases that
  // --min-overlap asks for (on 8 to 15), more than chance gives.
  const fs = new FileSystem();
  for (const name of ['R1.fastq', 'R2.fastq']) fs.put(name, new MemoryFile(new Uint8Array(await readFile(new URL(`../tests/data/pairs/${name}`, here)))));
  const done = await run(fs, 'preprocess', 'merge-pairs', 'R1.fastq', 'R2.fastq', 'merged.fastq.gz', '--max-differences', '1', '--no-log');
  assert.equal(done.code, 0, done.messages);
  const became = outcomesOf(await table(fs, 'merged.fastq.gz.pairs.tsv'));
  assert.deepEqual([became.pairs, became.merged, became.reasons.map((reason) => reason.outcome)], [150, 91, ['no overlap found', 'overlap too short', 'reads differ too much']]);
  assert.equal(mergedReadsOf(await table(fs, 'merged.fastq.gz.lengths.tsv')).merged, 91);
  const along = profileOf(await table(fs, 'merged.fastq.gz.qualities.tsv'));
  // Every merged read has a first base; fewer are as long as the longest.
  assert.equal(along[0].reads, 91);
  assert.ok(along[along.length - 1].reads < 91 && along[along.length - 1].reads > 0);
  assert.ok(along.every((place, at) => at === 0 || place.reads <= along[at - 1].reads));
  assert.ok(along.every((place) => place.p10 <= place.median && place.median <= place.p90 && place.readTwice >= 0 && place.readTwice <= 1));
  assert.ok(overlapOf(along));

  // The two reads before they are merged, over the hundred pairs that
  // overlap: the 91 merged and the 9 left out for their differences.
  // Each read is counted by its own cycle.
  const two = cyclesOf(await table(fs, 'merged.fastq.gz.two-reads.tsv'));
  assert.equal(two[0].cycle, 1);
  assert.deepEqual([two[0].forward.reads, two[0].reverse.reads], [100, 100]);
  for (const cycle of two) {
    for (const read of [cycle.forward, cycle.reverse]) {
      assert.ok(read.readTwice <= read.reads && read.differing <= read.readTwice && read.kept + read.lost <= read.differing);
      // A read has its qualities where it has a base, and nowhere else.
      assert.equal(read.median === null, read.reads === 0);
      if (read.reads > 0) assert.ok(read.p10 <= read.p25 && read.p25 <= read.median && read.median <= read.p75 && read.p75 <= read.p90);
    }
  }
  // What one read keeps the other loses.
  const total = (of) => two.reduce((sum, cycle) => sum + of(cycle), 0);
  assert.equal(total((cycle) => cycle.forward.kept), total((cycle) => cycle.reverse.lost));
  assert.equal(total((cycle) => cycle.forward.lost), total((cycle) => cycle.reverse.kept));
  assert.equal(total((cycle) => cycle.forward.differing), total((cycle) => cycle.reverse.differing));
  const differences = differencesOf(two);
  assert.ok(differences.differing > 0 && differences.differing < differences.readTwice);
  assert.equal(differences.settledByForward + differences.settledByReverse + differences.unsure, differences.differing);
  assert.equal(differences.settledByForward, total((cycle) => cycle.forward.kept));
  // Where the reads differ, each base has a quality.
  assert.ok(differences.forwardQuality > 0 && differences.forwardQuality <= 41 && differences.reverseQuality > 0 && differences.reverseQuality <= 41);
  assert.equal(differencesOf([]).forwardQuality, null);
  // The reads are laid out as in a merged read of the middle pair.
  const typical = typicalLengthOf(await table(fs, 'merged.fastq.gz.lengths.tsv'));
  assert.ok(typical >= 16 && typical <= 2 * two.length, String(typical));
  assert.equal(typicalLengthOf(await readTable(new Blob(['merged_length\tmerged\tnot_merged_for_differences\n200\t1\t0\n300\t2\t1\n400\t0\t1\n']))), 300);
  assert.equal(typicalLengthOf(await readTable(new Blob(['merged_length\tmerged\tnot_merged_for_differences\n']))), null);
  // A table that counts the reads by the place in the merged read, as
  // an analysis kept from before holds, has no cycles to read.
  assert.deepEqual(cyclesOf(await readTable(new Blob(['position\tforward_reads\treverse_reads\tread_twice\n1\t3\t0\t0\n']))), []);

  // What a limit on the lowest quality of a merged read would keep:
  // every merged pair without a limit, and fewer the stricter it is.
  const lowest = lowestQualitiesOf(await table(fs, 'merged.fastq.gz.lowest-qualities.tsv'));
  assert.deepEqual([lowest[0].quality, lowest.at(-1).quality, lowest[0].pairs], [0, 42, 91]);
  assert.ok(lowest.every((row, at) => at === 0 || row.pairs <= lowest[at - 1].pairs));
  assert.ok(lowest.at(-1).pairs < 91);
  assert.deepEqual(lowestQualitiesOf(await readTable(new Blob(['position\tpairs\n1\t3\n']))), []);

  // The settings the run had, by the names of its options.
  const settings = settingsOf(await table(fs, 'merged.fastq.gz.settings.tsv'));
  assert.deepEqual([settings.get('min-identity'), settings.get('max-differences'), settings.get('min-quality'), settings.get('min-overlap')], ['0.9', '1', '', '16']);
  assert.equal(settingsOf(null), null);
  assert.equal(settingsOf(await readTable(new Blob(['position\tpairs\n1\t3\n']))), null);
  // How pairs are spread over a measure: the values under which a
  // tenth, a quarter, half, three quarters and nine tenths lie.
  const spreadOver = quantilesOf([{ value: 9, count: 10 }, { value: 1, count: 5 }, { value: 2, count: 5 }, { value: 4, count: 0 }]);
  assert.deepEqual([spreadOver.count, spreadOver.low, spreadOver.lower, spreadOver.median, spreadOver.upper, spreadOver.high], [20, 1, 1, 2, 9, 9]);
  assert.deepEqual(spreadOver.counts, [{ value: 1, count: 5 }, { value: 2, count: 5 }, { value: 9, count: 10 }]);
  // Marks that lie as the pairs do: one for so many pairs, none lost
  // to rounding, and the same every time.
  const marks = marksOf(spreadOver.counts, 2);
  assert.equal(marks.length, 10);
  assert.deepEqual([1, 2, 9].map((value) => marks.filter((mark) => mark.value === value).length), [3, 2, 5]);
  assert.ok(marks.every((mark) => Math.abs(mark.across) <= 1 && Math.abs(mark.along) <= 0.5));
  assert.deepEqual(marksOf(spreadOver.counts, 2), marks);
  assert.equal(marksOf(spreadOver.counts, 1).length, 20);
  assert.equal(quantilesOf([{ value: 3, count: 0 }]), null);
  // A limit on the lowest quality splits the reads into those under it and the others.
  const split = lowestQualitySplit(lowest, 20);
  assert.equal(split.leftOut.count + split.merged.count, 91);
  assert.ok(split.leftOut.high < 20 && split.merged.low >= 20);

  // The pairs by the number of bases on which their reads differ: the
  // same hundred, nine of them left out.
  const byDifferences = pairsByDifferencesOf(await table(fs, 'merged.fastq.gz.differences.tsv'));
  assert.equal(byDifferences.pairs, 100);
  assert.equal(byDifferences.rows.reduce((sum, row) => sum + row.leftOut, 0), 9);
  // The nine left out differ at more bases than any merged pair.
  const byNumber = differencesSplit(byDifferences);
  assert.deepEqual([byNumber.leftOut.count, byNumber.merged.count], [9, 91]);
  assert.ok(byNumber.leftOut.low > 1 && byNumber.merged.high <= 1);
  assert.ok(byDifferences.rows.every((row, at) => at === 0 || row.differences > byDifferences.rows[at - 1].differences));
  // A few of them with both reads, ten at most for a number of
  // differences, laid out base by base.
  const sampled = sampledPairsOf(await table(fs, 'merged.fastq.gz.sampled-pairs.tsv'));
  for (const row of byDifferences.rows) {
    assert.equal(sampled.filter((pair) => pair.differences === row.differences).length, Math.min(10, row.merged + row.leftOut));
  }
  for (const pair of sampled) {
    for (const read of [pair.forward, pair.reverse, pair.merged]) assert.equal(read.qualities.length, read.bases.length);
    const lay = columnsOf(pair);
    // The reads differ where the table says, the merged read has one of
    // the two bases there, and it spans the columns of both reads.
    assert.equal(lay.differing.length, pair.differences);
    assert.equal(lay.overlap[1] - lay.overlap[0], pair.overlap);
    assert.ok(lay.differing.every((difference) => difference.column >= lay.overlap[0] && difference.column < lay.overlap[1] && ['forward', 'reverse'].includes(difference.kept)));
    assert.ok(lay.columns >= pair.merged.bases.length);
    assert.ok(['merged', 'reads differ too much'].includes(pair.outcome));
  }
  // A read that runs past the start of the other begins before it.
  const staggered = columnsOf({ forwardStart: 0, reverseStart: 2, overlap: 3, forward: { bases: 'ACGTT' }, reverse: { bases: 'GGACC' }, merged: { bases: 'ACC' } });
  assert.deepEqual([staggered.forwardAt, staggered.reverseAt, staggered.mergedAt, staggered.overlap, staggered.columns], [2, 0, 2, [2, 5], 7]);
  assert.deepEqual(staggered.differing, [{ column: 4, kept: 'reverse' }]);
  // A result without these tables has no pairs to show.
  assert.deepEqual(sampledPairsOf(await readTable(new Blob(['position\tforward_reads\n1\t3\n']))), []);
  // The pairs by the length of the overlap: the same hundred.
  const overlaps = overlapsOf(await table(fs, 'merged.fastq.gz.overlaps.tsv'));
  assert.equal(overlaps.pairs, 100);
  assert.equal(overlaps.rows.reduce((sum, row) => sum + row.leftOut, 0), 9);
  assert.ok(overlaps.low <= overlaps.median && overlaps.median <= overlaps.high);
  // What the share of the overlap would merge as the only limit: more
  // with a lower share, and with the lowest share the program accepts
  // beside --min-overlap 16 (0.69) every pair that overlaps.
  const identities = identitiesOf(await table(fs, 'merged.fastq.gz.identities.tsv'));
  // The table says how many of the pairs that agree on a share were merged:
  // with at most 1 differing base, 91 of the hundred.
  assert.deepEqual([identities.at(-1).pairs, identities.at(-1).merged], [100, 91]);
  // The share of its overlap on which a pair agrees, rounded down.
  assert.deepEqual([agreementOf({ overlap: 150, differences: 15 }), agreementOf({ overlap: 150, differences: 16 }), agreementOf({ overlap: 40, differences: 0 })], [90, 89, 100]);
  // The pairs by the share of the overlap that agrees: with nine tenths
  // as the limit none of the hundred is left out, with all of it most.
  assert.equal(agreementSplit(identities, 100, 0.9).leftOut, null);
  assert.equal(agreementSplit(identities, 100, 0.9).merged.count, 100);
  const strict = agreementSplit(identities, 100, 1);
  assert.equal(strict.leftOut.count + strict.merged.count, 100);
  assert.ok(strict.leftOut.high <= 99 && strict.merged.median === 100);
  // Pairs that agree on less than the table reaches count just under it.
  const under = agreementSplit([{ identity: 0.5, pairs: 6 }], 10, 0.9).leftOut;
  assert.deepEqual([under.count, under.low, under.median, under.high], [10, 49, 50, 50]);
  assert.deepEqual([identities[0].identity, identities.at(-1).identity, identities.at(-1).pairs], [1, 0.69, 100]);
  assert.ok(identities.every((row, at) => at === 0 || row.pairs >= identities[at - 1].pairs));
  // And that is what it merges: the share alone needs no number of differences.
  const alone = await run(fs, 'preprocess', 'merge-pairs', 'R1.fastq', 'R2.fastq', 'alone.fastq.gz', '--min-identity', '0.69', '--no-log');
  assert.equal(alone.code, 0, alone.messages);
  assert.equal(outcomesOf(await table(fs, 'alone.fastq.gz.pairs.tsv')).merged, 100);

  // A step that lets fewer than half through is shown as failed: the
  // share is counted from the table of outcomes.
  assert.equal(shareThrough(await table(fs, 'merged.fastq.gz.pairs.tsv'), 'merged', 'pairs'), 91 / 150);
  const became_of = (text) => readTable(new Blob([text]));
  assert.equal(shareThrough(await became_of('outcome\treads\tshare\ngiven to a donor\t120\t0.12\nno pair of indices\t880\t0.88\n'), 'given to a donor', 'reads'), 0.12);
  assert.equal(shareThrough(await became_of('outcome\treads\tshare\nno pair of indices\t880\t1.0\n'), 'given to a donor', 'reads'), 0);
  assert.equal(shareThrough(await became_of('outcome\treads\tshare\n'), 'given to a donor', 'reads'), null);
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

test('what is excluded at a step is a list of names, and the program sorts the rows', async () => {
  // The choice: names of donors and alleles.
  let choice = nothing();
  assert.equal(isNothing(choice), true);
  choice = withName(choice, 'donors', 'D2', true);
  choice = withName(choice, 'donors', 'D2', true);
  choice = withName(choice, 'donors', 'D9', true);
  choice = withName(choice, 'alleles', 'IGHV1-2*02_S0001', true);
  choice = withName(choice, 'alleles', 'IGHV3-9*01', true);
  choice = withName(choice, 'alleles', 'IGHV3-9*01', false);
  assert.deepEqual(choice, { donors: ['D2', 'D9'], alleles: ['IGHV1-2*02_S0001'] });
  assert.equal(countOf(choice), 3);
  assert.equal(isNothing(choice), false);

  // The tables are named after the result of the step.
  assert.deepEqual(tablesFor('plate7-alleles.tsv.gz'), { included: 'plate7-alleles.included.tsv', excluded: 'plate7-alleles.excluded.tsv', includedFile: 'plate7-alleles.included.tsv.gz', excludedFile: 'plate7-alleles.excluded.tsv.gz' });
  assert.equal(tablesFor('genotypes.tsv').includedFile, 'genotypes.included.tsv.gz');
  assert.deepEqual(commandFor('alleles.tsv.gz', choice), ['table', 'exclude', 'alleles.tsv.gz', 'alleles.included.tsv', '--excluded', 'alleles.excluded.tsv', '--donors', 'D2', 'D9', '--alleles', 'IGHV1-2*02_S0001', '--no-log']);
  assert.deepEqual(commandFor('alleles.tsv.gz', { donors: [], alleles: ['A*01'] }).slice(6), ['--alleles', 'A*01', '--no-log']);

  // The program does the sorting; the page reads what it said.
  const rows = [
    'well\tdonor\tgene\tallele_name\tnearest_allele\tdb_distance\tcount',
    '1\tD1\tIGHV1-2\tIGHV1-2*02\tIGHV1-2*02\t0\t20',
    '1\tD1\tIGHV1-2\tIGHV1-2*02_S0001\tIGHV1-2*02\t1\t9',
    '2\tD2\tIGHV1-2\tIGHV1-2*02\tIGHV1-2*02\t0\t14',
    '3\tD3\tIGHV1-2\tIGHV1-2*02_S0001\tIGHV1-2*02\t1\t7',
    '3\tD3\tIGHV3-9\tIGHV3-9*01\tIGHV3-9*01\t0\t0.50',
  ];
  const fs = new FileSystem();
  fs.put('alleles.tsv', new MemoryFile(new TextEncoder().encode(`${rows.join('\n')}\n`)));
  const whole = await table(fs, 'alleles.tsv');
  assert.deepEqual(listOf(whole), {
    donors: [{ name: 'D1', wells: [1], rows: 2 }, { name: 'D2', wells: [2], rows: 1 }, { name: 'D3', wells: [3], rows: 2 }],
    alleles: [
      { name: 'IGHV1-2*02', gene: 'IGHV1-2', rows: 2, isNew: false, donors: 2 },
      { name: 'IGHV1-2*02_S0001', gene: 'IGHV1-2', rows: 2, isNew: true, donors: 2 },
      { name: 'IGHV3-9*01', gene: 'IGHV3-9', rows: 1, isNew: false, donors: 1 },
    ],
  });
  const done = await run(fs, ...commandFor('alleles.tsv', choice));
  assert.equal(done.code, 0, done.messages);
  const { includedFile, excludedFile } = tablesFor('alleles.tsv');
  // The two tables are written under the names the page gave, packed.
  const left = [...fs.files.keys()].filter((path) => path !== 'alleles.tsv');
  assert.ok(left.includes(includedFile) && left.includes(excludedFile));
  const text = async (path) => new TextDecoder().decode(new Uint8Array(await new Response(new Blob([fs.files.get(path).bytes()]).stream().pipeThrough(new DecompressionStream('gzip'))).arrayBuffer()));
  // The rows are the lines of the table, as they were.
  assert.equal(await text(includedFile), `${[rows[0], rows[1], rows[5]].join('\n')}\n`);
  assert.equal(await text(excludedFile), `${[rows[0], rows[2], rows[3], rows[4]].join('\n')}\n`);
  // How many rows went where is counted in the tables, not read out of a sentence of the program.
  assert.deepEqual([await rowsIn(blobOf(fs, excludedFile)), await rowsIn(blobOf(fs, includedFile))], [3, 2]);
  // A donor whose name begins with a minus is excluded as any other, and so is a table of such a name.
  const minus = 'donor\tallele_name\n-5\tIGHV1-2*02\nD2\tIGHV1-2*02\nD3\tIGHV3-30*18\n';
  for (const name of ['minus.tsv', '-5.tsv']) {
    fs.put(name, new MemoryFile(new TextEncoder().encode(minus)));
    const sorted = await run(fs, ...commandFor(name, { donors: ['-5', 'D2'], alleles: [] }));
    assert.equal(sorted.code, 0, sorted.messages);
    assert.equal(await text(tablesFor(name).includedFile), 'donor\tallele_name\nD3\tIGHV3-30*18\n');
    assert.equal(await text(tablesFor(name).excludedFile), 'donor\tallele_name\n-5\tIGHV1-2*02\nD2\tIGHV1-2*02\n');
  }
  // Rows are counted as `readTable` reads them, without the first line; a table the program refuses has none to count.
  assert.equal(await rowsIn(new Blob(['a\tb\r\n1\t2\r\n3\t4'])), 2);
  assert.equal(await rowsIn(new Blob(['a\tb\n'])), 0);
  await assert.rejects(rowsIn(new Blob(['a\tb\r\n1\t2\r\n\r\n3\t4'])), /line 3 is empty/);
  await assert.rejects(rowsIn(new Blob([''])), /the file is empty/);

  // A table without donors or without alleles has none to exclude.
  const pairs = await readTable(new Blob(['allele_a\tallele_b\tphi\nA*01\tB*01\t0.9\n']));
  assert.deepEqual(listOf(pairs), { donors: [], alleles: [] });
  const genotypes = await readTable(new Blob(['donor\tgene\tgenotype\nD1\tIGHV1-2\theterozygous\nD1\tIGHV3-9\thomozygous\n']));
  assert.deepEqual(listOf(genotypes), { donors: [{ name: 'D1', wells: [], rows: 2 }], alleles: [] });
  // The table of reads is not gone through: the plate has its donors, with their reads.
  const { model } = await plateFrom({
    wells: await readTable(new Blob(['well\tdonor\tforward_index\treverse_index\tcount\n1\tD1\tAA\tCC\t120\n3\tD3\tAG\tCG\t80\n'])),
    sheet: { name: 'indices.tsv', blob: new Blob(['forward_index\treverse_index\tdonor\nAA\tCC\tD1\nAC\tCA\tD2\nAG\tCG\tD3\n']) },
  });
  assert.deepEqual(donorsOfPlate(model), [{ name: 'D1', wells: [1], rows: 120 }, { name: 'D3', wells: [3], rows: 80 }]);
});

test('a step is out of date when what it reads has changed since it ran', () => {
  const steps = (changes = {}) => [
    { id: 'alleles', done: true, read: { input: 'reads.tsv.gz#3' }, reads: { input: 'reads.tsv.gz#3' }, from: [] },
    { id: 'chimera', done: true, read: { input: 'alleles.tsv.gz#5' }, reads: { input: 'alleles.tsv.gz#5' }, from: ['alleles'] },
    { id: 'genome', done: false, read: null, reads: { tsv: 'chimeras.tsv.gz#7' }, from: ['chimera'] },
    { id: 'genotype', done: true, read: { input: 'chimeras.tsv.gz#7' }, reads: { input: 'chimeras.tsv.gz#7' }, from: ['chimera'] },
    // Run by an earlier version of the page: what it read is not known.
    { id: 'haplotypes', done: true, read: null, reads: { input: 'chimeras.tsv.gz#7' }, from: [] },
  ].map((step) => ({ ...step, ...changes[step.id] }));
  assert.deepEqual(behind(steps()), []);
  // An allele is excluded after "Find new alleles": "Chimeras" would now
  // read the table without it, and what reads from "Chimeras" follows.
  assert.deepEqual(behind(steps({ chimera: { reads: { input: 'alleles.included.tsv.gz#9' } } })), ['chimera', 'genotype']);
  // The same file written anew is another file.
  assert.deepEqual(behind(steps({ genotype: { reads: { input: 'chimeras.tsv.gz#11' } } })), ['genotype']);
  // The steps that read the alleles take the table of the last step that wrote it.
  for (const id of ['genotype', 'haplotypes']) assert.deepEqual(stepById(id).inputs.input.from, ['genome', 'chimera', 'alleles', 'exact']);
});

test('the haplotypes of the example are read from the table of the program', async () => {
  const fs = await exampleFiles();
  for (const args of [
    ['preprocess', 'demultiplex', 'plate.fastq.gz', 'indices.tsv', 'reads-by-donor.tsv'],
    ['discover', 'alleles', 'reads-by-donor.tsv.gz', 'IGHV.fasta', 'alleles.tsv', '--gene', 'V'],
    // As the step of the page runs it.
    ['analyze', 'haplotypes', 'alleles.tsv.gz', 'haplotypes.tsv', '--blocks-output', 'haplotypes-blocks.tsv', '--donors-output', 'haplotypes-of-donors.tsv', '--pairs-output', 'haplotypes-pairs.tsv', '--same-gene-output', 'haplotypes-same-gene.tsv'],
  ]) {
    const done = await run(fs, ...args);
    assert.equal(done.code, 0, done.messages);
  }
  const result = await table(fs, 'haplotypes.tsv');
  assert.deepEqual(result.columns, ['locus', 'stretch_id', 'stretch_genes', 'stretch_accounted', 'stretch_settled', 'haplotype_id', 'chromosomes', 'frequency', 'donors', 'donors_sure', 'support', 'common', 'gene', 'gene_at', 'allele']);
  const stretches = stretchesOf(result);
  // The genes stand as their names place them along the locus.
  const genes = stretches.flatMap((stretch) => stretch.genes);
  assert.deepEqual(genes, ['IGHV5-51', 'IGHV3-48', 'IGHV4-34', 'IGHV3-21', 'IGHV1-18', 'IGHV3-15', 'IGHV3-11', 'IGHV1-3', 'IGHV1-2', 'IGHV6-1']);
  assert.ok(stretches.every((stretch) => stretch.locus === 'IGH'));

  // The four neighbouring genes that come in two versions of the
  // chromosome are in one stretch, and the two versions are haplotypes of it.
  const four = stretches.find((stretch) => stretch.genes.includes('IGHV1-18'));
  for (const gene of ['IGHV3-21', 'IGHV3-15', 'IGHV3-11']) assert.ok(four.genes.includes(gene), gene);
  const from = four.genes.indexOf('IGHV3-21');
  const versions = four.haplotypes.filter((haplotype) => haplotype.common).map((haplotype) => haplotype.alleles.slice(from, from + 4).join(' '));
  assert.ok(versions.includes('IGHV3-21*01 IGHV1-18*01 IGHV3-15*01 IGHV3-11*01'), versions.join('; '));
  assert.ok(versions.includes('IGHV3-21*01_S0945 IGHV1-18*04 IGHV3-15*07 IGHV3-11*06'), versions.join('; '));
  // The one on most chromosomes comes first, and a haplotype has an allele, or none, for every gene.
  assert.ok(four.haplotypes[0].chromosomes >= four.haplotypes[1].chromosomes);
  assert.ok(four.haplotypes.every((haplotype) => haplotype.alleles.length === four.genes.length));
  assert.ok(four.accounted > 0.9);

  // The new allele of IGHV1-2 lies beside one allele of IGHV1-3, on about nine chromosomes.
  const two = stretches.find((stretch) => stretch.genes.includes('IGHV1-2'));
  const beside = two.haplotypes.find((haplotype) => haplotype.alleles.includes('IGHV1-2*02_S2215'));
  assert.deepEqual(beside.alleles, ['IGHV1-3*02', 'IGHV1-2*02_S2215']);
  assert.ok(beside.common && Math.abs(beside.chromosomes - 9) < 1.5 && beside.donorsSure >= 3, JSON.stringify(beside));

  // In every column the allele on most chromosomes comes first.
  const ranks = allelesByGene(two);
  assert.equal(ranks[1][0], 'IGHV1-2*02');
  assert.ok(ranks[1].includes('IGHV1-2*02_S2215'));

  // The two haplotypes of every donor in every stretch.
  const donors = await table(fs, 'haplotypes-of-donors.tsv');
  assert.equal(donors.rows.length, 92 * stretches.length);

  // What lies on the chromosomes with one allele, as the program wrote it.
  const pairs = togetherOf(await table(fs, 'haplotypes-pairs.tsv'));
  assert.ok(pairs.every((pair) => stretches.find((stretch) => stretch.id === pair.stretch).genes.includes(pair.a.gene)));
  const withNew = besideOf(pairs, two, 'IGHV1-2', 'IGHV1-2*02_S2215');
  assert.ok(Math.abs(withNew.chromosomes - beside.chromosomes) < 0.2);
  assert.deepEqual(withNew.genes.map((gene) => gene.gene), ['IGHV1-3']);
  // All its chromosomes have IGHV1-3*02; all nine donors with it show both.
  const neighbour = withNew.genes[0].alleles[0];
  assert.equal(neighbour.allele, 'IGHV1-3*02');
  assert.ok(neighbour.share > 0.95 && neighbour.both > neighbour.expected * 2, JSON.stringify(neighbour));
  assert.equal(neighbour.donorsBoth, 9);
  assert.ok(neighbour.donorsSure >= 3 && neighbour.donorsSure <= 9);
  // Seen from the other side: IGHV1-3*02 is on more chromosomes, and only some have the new allele.
  const fromNeighbour = besideOf(pairs, two, 'IGHV1-3', 'IGHV1-3*02');
  assert.ok(fromNeighbour.chromosomes > withNew.chromosomes);
  const back = fromNeighbour.genes[0].alleles.find((other) => other.allele === 'IGHV1-2*02_S2215');
  assert.ok(back.share < 0.9 && back.both === neighbour.both);
  // The shares of the alleles of a gene on those chromosomes are all of them.
  for (const gene of besideOf(pairs, four, 'IGHV1-18', 'IGHV1-18*04').genes) {
    const sum = gene.alleles.reduce((total, other) => total + other.share, 0);
    assert.ok(sum > 0.9 && sum < 1.02, `${gene.gene} ${sum}`);
    assert.ok(gene.alleles.every((other, at) => at === 0 || other.both <= gene.alleles[at - 1].both));
  }
  // The blocks, as the program wrote them: the new allele with its
  // neighbour, on the nine chromosomes with it, and many donors sure of it.
  const blocks = blocksOf(await table(fs, 'haplotypes-blocks.tsv'));
  const ofTwo = blocks.get(two.id);
  const blockOfNew = ofTwo.find((block) => block.alleles.some((entry) => entry.allele === 'IGHV1-2*02_S2215'));
  assert.deepEqual(blockOfNew.alleles, [{ gene: 'IGHV1-3', allele: 'IGHV1-3*02' }, { gene: 'IGHV1-2', allele: 'IGHV1-2*02_S2215' }]);
  assert.ok(Math.abs(blockOfNew.chromosomes - beside.chromosomes) < 0.2 && blockOfNew.support === 'strong' && blockOfNew.donorsSure >= 5, JSON.stringify(blockOfNew));
  assert.ok(beside.support === 'strong' && four.haplotypes[0].support === 'strong');
  // The rarer version of the four genes is a block of three of its
  // alleles; with the fourth it is a block on fewer chromosomes. The
  // block on most chromosomes comes first.
  const ofFour = blocks.get(four.id);
  const named = ofFour.map((block) => block.alleles.map((entry) => entry.allele).join(' '));
  assert.ok(named.includes('IGHV3-21*01_S0945 IGHV1-18*04 IGHV3-15*07'), named.join('; '));
  assert.ok(named.includes('IGHV3-21*01_S0945 IGHV1-18*04 IGHV3-15*07 IGHV3-11*06'), named.join('; '));
  assert.ok(ofFour.every((block, at) => at === 0 || block.chromosomes <= ofFour[at - 1].chromosomes));
  // Every block is of its stretch, has two alleles or more, and enough chromosomes.
  for (const stretch of stretches) {
    for (const block of blocks.get(stretch.id) ?? []) {
      assert.ok(block.alleles.length >= 2 && block.chromosomes >= 4);
      assert.ok(block.alleles.every((entry) => stretch.genes.includes(entry.gene)));
    }
  }

  // Of an allele that is in no stretch, nothing is said.
  assert.equal(besideOf(pairs, two, 'IGHV1-2', 'IGHV1-2*99'), null);

  // No two alleles of one gene are in the same donors more often than chance brings about here.
  const sameGene = sameGeneOf(await table(fs, 'haplotypes-same-gene.tsv'));
  assert.ok(sameGene.length > 0);
  assert.ok(sameGene.every((pair) => pair.a.split('*')[0] === pair.gene && pair.b.split('*')[0] === pair.gene && pair.both > 0));
  assert.deepEqual(sameGene.filter((pair) => pair.often), []);
});

test('a table of haplotypes is put back together, none included', async () => {
  const text = [
    'locus\tstretch_id\tstretch_genes\tstretch_accounted\thaplotype_id\tchromosomes\tfrequency\tdonors\tdonors_sure\tsupport\tcommon\tgene\tgene_at\tallele',
    'IGH\t1\t2\t0.95\t1\t60.5\t0.63\t40\t30\tstrong\ttrue\tA\t1\tA*01',
    'IGH\t1\t2\t0.95\t1\t60.5\t0.63\t40\t30\tstrong\ttrue\tB\t2\tB*01',
    'IGH\t1\t2\t0.95\t2\t30.0\t0.31\t25\t9\tstrong\ttrue\tB\t2\t',
    'IGH\t1\t2\t0.95\t2\t30.0\t0.31\t25\t9\tstrong\ttrue\tA\t1\tA*02',
    'IGH\t1\t2\t0.95\t3\t1.0\t0.01\t1\t0\tweak\tfalse\tA\t1\tA*01',
    'IGH\t1\t2\t0.95\t3\t1.0\t0.01\t1\t0\tweak\tfalse\tB\t2\tB*02',
    '\t2\t1\t1.0\t1\t96\t1.0\t48\t48\tstrong\ttrue\tmystery\t1\tmystery*01',
  ].join('\n');
  const stretches = stretchesOf(await readTable(new Blob([`${text}\n`])));
  assert.deepEqual(stretches.map((stretch) => [stretch.id, stretch.locus, stretch.genes, stretch.accounted]), [[1, 'IGH', ['A', 'B'], 0.95], [2, null, ['mystery'], 1]]);
  assert.deepEqual(stretches[0].haplotypes, [
    { id: 1, chromosomes: 60.5, frequency: 0.63, donors: 40, donorsSure: 30, support: 'strong', common: true, alleles: ['A*01', 'B*01'] },
    // No allele of B on this chromosome.
    { id: 2, chromosomes: 30, frequency: 0.31, donors: 25, donorsSure: 9, support: 'strong', common: true, alleles: ['A*02', ''] },
    { id: 3, chromosomes: 1, frequency: 0.01, donors: 1, donorsSure: 0, support: 'weak', common: false, alleles: ['A*01', 'B*02'] },
  ]);
  // Only the common haplotypes decide which allele of a gene comes first.
  assert.deepEqual(allelesByGene(stretches[0]), [['A*01', 'A*02'], ['B*01', '']]);
  assert.deepEqual(stretchesOf({ columns: ['gene'], rows: [] }), []);
});

test('the pairs of alleles and the alleles of one gene are read from their tables', async () => {
  const pairs = togetherOf(await readTable(new Blob([[
    'locus\tstretch_id\tgene_a\tallele_a\tgene_b\tallele_b\tchromosomes_a\tchromosomes_b\tchromosomes_both\tchromosomes_both_expected\ta_with_b\tb_with_a\tdonors_both\tdonors_sure\ta_comes_with_b\tb_comes_with_a\tsupport',
    'IGH\t1\tA\tA*01\tB\tB*01\t60.0\t70.0\t55.0\t42.0\t0.917\t0.786\t40\t31\ttrue\tfalse\tstrong',
    'IGH\t1\tA\tA*01\tB\t\t60.0\t20.0\t5.0\t12.0\t0.083\t0.25\t\t2\tfalse\tfalse\tweak',
    'IGH\t1\tA\tA*02\tB\tB*01\t40.0\t70.0\t15.0\t28.0\t0.375\t0.214\t12\t4\tfalse\tfalse\tmoderate',
    'IGH\t2\tC\tC*01\tD\tD*01\t9.0\t9.0\t9.0\t0.8\t1.0\t1.0\t9\t9\ttrue\ttrue\tstrong',
  ].join('\n') + '\n'])));
  assert.equal(pairs.length, 4);
  const stretch = { id: 1, genes: ['A', 'B'] };
  // From the first allele of a pair, and from the second.
  assert.deepEqual(besideOf(pairs, stretch, 'A', 'A*01'), {
    chromosomes: 60,
    genes: [{ gene: 'B', alleles: [
      { allele: 'B*01', both: 55, share: 0.917, expected: 42, donorsBoth: 40, donorsSure: 31, support: 'strong' },
      // No allele of B on five of them: that is not seen in a donor.
      { allele: '', both: 5, share: 0.083, expected: 12, donorsBoth: null, donorsSure: 2, support: 'weak' },
    ] }],
  });
  assert.deepEqual(besideOf(pairs, stretch, 'B', 'B*01').genes[0].alleles.map((other) => [other.allele, other.share]), [['A*01', 0.786], ['A*02', 0.214]]);
  assert.equal(besideOf(pairs, stretch, 'B', '').chromosomes, 20);
  // The pairs of another stretch are not its own.
  assert.equal(besideOf(pairs, stretch, 'C', 'C*01'), null);
  assert.deepEqual(togetherOf({ columns: ['gene'], rows: [] }), []);

  const blocks = blocksOf(await readTable(new Blob([[
    'locus\tstretch_id\tblock_id\tblock_alleles\tchromosomes\tdonors_sure\tsupport\tgene\tgene_at\tallele',
    'IGH\t1\t1\t2\t63.0\t52\tstrong\tB\t2\tB*04',
    'IGH\t1\t1\t2\t63.0\t52\tstrong\tA\t1\tA*02',
    'IGH\t1\t2\t2\t5.0\t1\tweak\tA\t1\tA*03',
    'IGH\t1\t2\t2\t5.0\t1\tweak\tC\t3\t',
    'IGH\t3\t1\t2\t9.3\t9\tstrong\tD\t7\tD*01',
    'IGH\t3\t1\t2\t9.3\t9\tstrong\tE\t8\tE*02',
  ].join('\n') + '\n'])));
  assert.deepEqual([...blocks.keys()], [1, 3]);
  assert.deepEqual(blocks.get(1), [
    // The alleles in the order of the genes.
    { id: 1, chromosomes: 63, donorsSure: 52, support: 'strong', alleles: [{ gene: 'A', allele: 'A*02' }, { gene: 'B', allele: 'B*04' }] },
    // No allele of C is part of this block.
    { id: 2, chromosomes: 5, donorsSure: 1, support: 'weak', alleles: [{ gene: 'A', allele: 'A*03' }, { gene: 'C', allele: '' }] },
  ]);
  assert.equal(blocksOf({ columns: ['gene'], rows: [] }).size, 0);

  const same = sameGeneOf(await readTable(new Blob([[
    'gene\tallele_a\tallele_b\tdonors_a\tdonors_b\tdonors_both\tdonors_both_expected\tp_value\tq_value\tmore_than_chance',
    'A\tA*01\tA*02\t35\t35\t14\t19.4\t0.99\t1.0\tfalse',
    'A\tA*01\tA*01_S1\t35\t30\t30\t16.7\t3.8e-13\t3.4e-12\ttrue',
  ].join('\n') + '\n'])));
  // The pair least explained by chance first.
  assert.deepEqual(same.map((pair) => [pair.b, pair.often]), [['A*01_S1', true], ['A*02', false]]);
  assert.deepEqual(same[0], { gene: 'A', a: 'A*01', b: 'A*01_S1', donorsA: 35, donorsB: 30, both: 30, expected: 16.7, q: 3.4e-12, often: true });
});

test('the wells are coloured against the usual well, from the poor end to the good end', () => {
  const metric = (id) => METRICS.find((entry) => entry.id === id);
  const near = (actual, expected) => assert.ok(Math.abs(actual - expected) < 1e-9, `${actual} is not ${expected}`);

  // Reads: more is better. The median is the middle; each side reaches to the farthest well.
  const reads = scaleOf(metric('reads'), [1000, 1200, 800, 100, 3000, null]);
  assert.deepEqual([reads.sides, reads.log, reads.low, reads.middle, reads.high], [true, false, 100, 1000, 3000]);
  near(reads.at(1000), 0);
  near(reads.at(100), -1);
  near(reads.at(3000), 1);
  near(reads.at(2000), 0.5);
  near(reads.at(0), -1);
  near(reads.at(9000), 1);
  // Wells that are all alike stay pale: a side reaches at least half the median away.
  const alike = scaleOf(metric('reads'), [1000, 1020, 990]);
  assert.deepEqual([alike.low, alike.middle, alike.high], [500, 1000, 1500]);
  near(alike.at(1020), 0.04);
  // Expected errors: fewer is better, so the high end is the poor one.
  const errors = scaleOf(metric('readErrors'), [0.4, 0.5, 0.6, 2.5]);
  assert.equal(errors.middle, 0.55);
  near(errors.at(2.5), -1);
  near(errors.at(0.4), (0.55 - 0.4) / 0.275);
  // On a logarithmic scale a tenth is as far from the usual well as ten times.
  const byFactor = scaleOf(metric('reads'), [10, 100, 1000], { log: true });
  assert.deepEqual([byFactor.log, byFactor.low, byFactor.middle, byFactor.high], [true, 10, 100, 1000]);
  near(byFactor.at(10), -1);
  near(byFactor.at(1000), 1);
  near(byFactor.at(0), -1);
  near(scaleOf(metric('reads'), [100, 100, 150], { log: true }).at(150), Math.log(1.5) / Math.log(2));
  // A measure that is no count of reads has no such scale.
  assert.equal(scaleOf(metric('readErrors'), [0.4, 0.6], { log: true }).log, false);

  // A measure without a good and a bad end says how much there is, from nothing to the most.
  const known = scaleOf(metric('known'), [10, 20, 0, null]);
  assert.deepEqual([known.sides, known.low, known.high, known.at(10), known.at(0), known.at(20)], [false, 0, 20, 0.5, 0, 1]);
  const spilled = scaleOf(metric('spill'), [9, 99, 0], { log: true });
  assert.deepEqual([spilled.sides, spilled.log, spilled.at(99), spilled.at(0)], [false, true, 1, 0]);
  near(spilled.at(9), 0.5);
  // Nothing known anywhere: nothing to colour, and nothing breaks.
  const none = scaleOf(metric('reads'), []);
  assert.deepEqual([none.low, none.middle, none.high], [0, 0, 1]);
  // Which end is the good one is said for every measure that has one.
  assert.deepEqual(METRICS.filter((entry) => entry.better).map((entry) => [entry.id, entry.better]), [['reads', 'high'], ['readErrors', 'low'], ['overlapDifferences', 'low'], ['differingReads', 'low'], ['few', 'low'], ['errors', 'low']]);
});

// The columns are those of version 0.13 and before, whose results still open.
test('a donor that may hold reads of another well is marked, with the well they may come from', async () => {
  const columns = ['well', 'donor', 'gene', 'allele_name', 'count', 'ratio', 'allele_few_reads', 'donor_alleles_few_reads', 'plate_alleles_few_reads_limit', 'donor_possible_spill', 'donor_spill_from', 'donor_spill_alleles', 'spill_from', 'spill_from_count'];
  const rows = [
    // E7 (well 55) carries the alleles; D7 (well 43) has some of its reads; A1 is on its own.
    [55, 'east', 'IGHV1-2', 'IGHV1-2*04', 212, 1, 'false', 0, 2.5, 'false', '', '', '', ''],
    [55, 'east', 'IGHV3-7', 'IGHV3-7*03', 180, 1, 'false', 0, 2.5, 'false', '', '', '', ''],
    [43, 'dee', 'IGHV1-2', 'IGHV1-2*02', 300, 1, 'false', 9, 2.5, 'true', 'east;north', '6;3', '', ''],
    [43, 'dee', 'IGHV1-2', 'IGHV1-2*04', 40, 0.13, 'true', 9, 2.5, 'true', 'east;north', '6;3', 'east', 212],
    [43, 'dee', 'IGHV3-7', 'IGHV3-7*01', 250, 1, 'false', 9, 2.5, 'true', 'east;north', '6;3', '', ''],
    [1, 'alone', 'IGHV1-2', 'IGHV1-2*02', 200, 1, 'false', 1, 2.5, 'false', '', '', '', ''],
  ];
  const model = new PlateModel();
  model.addAlleles('known', await readTable(new Blob([`${[columns, ...rows].map((row) => row.join('\t')).join('\n')}\n`])));
  const dee = model.wells.get(43);
  // What is said of the donor counts the alleles that are not reported too.
  assert.deepEqual(dee.spill, { few: 9, ratio: null, older: { limit: 2.5 }, possible: true, from: [{ donor: 'east', alleles: 6 }, { donor: 'north', alleles: 3 }] });
  assert.deepEqual(model.wells.get(1).spill, { few: 1, ratio: null, older: { limit: 2.5 }, possible: false, from: [] });
  // The reported allele that may come from the other well, with its reads there.
  const foreign = dee.known.find((allele) => allele.allele === 'IGHV1-2*04');
  assert.deepEqual([foreign.fewReads, foreign.spillFrom, foreign.spillFromReads], [true, 'east', 212]);
  const own = dee.known.find((allele) => allele.allele === 'IGHV1-2*02');
  assert.deepEqual([own.fewReads, own.spillFrom, own.spillFromReads], [false, null, null]);
  // The wells can be coloured by the number of alleles with few reads.
  const few = availableMetrics(model).find((metric) => metric.id === 'few');
  assert.deepEqual([43, 55, 1].map((number) => few.value(model.wells.get(number))), [9, 0, 1]);
  // And by the reads that may have gone from a well into others: here
  // the 40 reads of the one reported allele that is put down to E7.
  assert.deepEqual(dee.took, { reads: 40, alleles: 1 });
  assert.deepEqual(model.wells.get(55).gave, { reads: 40, alleles: 1, into: [{ well: 43, donor: 'dee', reads: 40, alleles: 1 }] });
  assert.equal(model.wells.get(1).gave, undefined);
  const spilled = availableMetrics(model).find((metric) => metric.id === 'spill');
  assert.deepEqual([55, 43, 1].map((number) => spilled.value(model.wells.get(number))), [40, 0, null]);
  assert.deepEqual([spilled.poor, spilled.counts, spilled.better], [true, true, undefined]);

  // On the plate: the marked well, and the wells its reads may come from.
  // A donor that has no well on the plate gets no arrow.
  const spills = spillOn(model, 0);
  assert.equal(spills.length, 1);
  assert.equal(spills[0].well.place.name, 'D7');
  assert.equal(spills[0].few, 9);
  assert.deepEqual(spills[0].from.map((source) => [source.donor, source.alleles, source.well?.place.name ?? null]), [['east', 6, 'E7'], ['north', 3, null]]);
  assert.deepEqual(spillOn(model, 1), []);

  // A table without the columns (of another step, or written earlier) marks nothing.
  const plain = new PlateModel();
  plain.addAlleles('known', await readTable(new Blob(['well\tdonor\tgene\tallele_name\tcount\tratio\n1\talone\tIGHV1-2\tIGHV1-2*02\t200\t1\n'])));
  assert.equal(plain.wells.get(1).spill, undefined);
  assert.ok(!availableMetrics(plain).some((metric) => ['few', 'spill'].includes(metric.id)));
  // Read again without them, what was said before is gone.
  model.addAlleles('known', await readTable(new Blob(['well\tdonor\tgene\tallele_name\tcount\tratio\n43\tdee\tIGHV1-2\tIGHV1-2*02\t300\t1\n'])));
  assert.equal(model.wells.get(43).spill, undefined);

  // What the mark rests on, as the program writes it beside the result:
  // every allele with few reads, and the donors that carry it as a main allele.
  const marked = new PlateModel();
  marked.addAlleles('known', await readTable(new Blob([`${[columns, ...rows].map((row) => row.join('\t')).join('\n')}\n`])));
  const restsColumns = ['donor', 'gene', 'allele_name', 'count', 'ratio', 'reads_share', 'reported', 'other_donor', 'other_count', 'other_reads_share', 'share_times', 'accounts', 'is_spill_from', 'other_foreign_alleles', 'other_foreign_alleles_found'];
  const restsRows = [
    ['dee', 'IGHV1-2', 'IGHV1-2*04', 40, 0.1333, 0.05, 'true', 'east', 212, 0.5, 10, 'true', 'true', 2, 2],
    ['dee', 'IGHV1-2', 'IGHV1-2*04', 40, 0.1333, 0.05, 'true', 'alone', 90, 0.1, 2, 'false', 'false', 5, 2],
    ['dee', 'IGHV1-2', 'IGHV1-2*04', 40, 0.1333, 0.05, 'true', 'south', 200, 0.5, 10, 'true', 'false', 6, 2],
    ['dee', 'IGHV3-7', 'IGHV3-7*03', 6, 0.024, 0.0075, 'false', 'east', 180, 0.45, 60, 'true', 'true', 2, 2],
    ['dee', 'IGHV3-7', 'IGHV3-7*03', 6, 0.024, 0.0075, 'false', 'south', 170, 0.4, 53.3, 'true', 'false', 6, 2],
    ['dee', 'IGHV4-4', 'IGHV4-4*02', 5, 0.02, 0.00625, 'false', 'alone', 100, 0.11, 17.6, 'true', 'false', 5, 2],
    ['dee', 'IGHV5-51', 'IGHV5-51*03', 4, 0.02, 0.005, 'false', '', '', '', '', '', '', '', ''],
    ['nobody', 'IGHV1-2', 'IGHV1-2*04', 3, 0.1, 0.01, 'false', 'east', 212, 0.5, 50, 'true', 'false', 2, 1],
  ];
  marked.addSpillEvidence(await readTable(new Blob([`${[restsColumns, ...restsRows].map((row) => row.join('\t')).join('\n')}\n`])));
  const rests = marked.wells.get(43).spill.rests;
  assert.deepEqual(rests.map((allele) => [allele.allele, allele.reads, allele.share, allele.reported, allele.others.length]), [
    ['IGHV1-2*04', 40, 0.05, true, 3], ['IGHV3-7*03', 6, 0.0075, false, 2], ['IGHV4-4*02', 5, 0.00625, false, 1], ['IGHV5-51*03', 4, 0.005, false, 0]]);
  assert.deepEqual(rests[0].others[0], { donor: 'east', well: null, reads: 212, share: 0.5, times: 10, named: true, foreign: 2, found: 2, ratio: null });
  // With this table the reads of the alleles that are not reported are counted too:
  // 40 and 6 reads are put down to E7, none to the wells that are not named.
  assert.deepEqual(marked.wells.get(43).took, { reads: 46, alleles: 2 });
  assert.deepEqual(marked.wells.get(55).gave, { reads: 46, alleles: 2, into: [{ well: 43, donor: 'dee', reads: 46, alleles: 2 }] });
  assert.equal(marked.wells.get(1).gave, undefined);
  // A donor without alleles in the result has no well to hang it on; the others have nothing.
  assert.equal(marked.wells.get(55).spill.rests, undefined);
  // The other wells, the one that is named first. `south` carries as
  // many of the alleles as `east` and `alone`; of its own four of six are
  // missing here, of `alone` three of five.
  assert.deepEqual(wellsBehind(rests), [
    { donor: 'east', well: null, alleles: 2, foreign: 2, found: 2, ratio: null, named: true },
    { donor: 'alone', well: null, alleles: 2, foreign: 5, found: 2, ratio: null, named: false },
    { donor: 'south', well: null, alleles: 2, foreign: 6, found: 2, ratio: null, named: false }]);
  // The alleles beside one well: those it carries first, the largest
  // difference first; then what it does not carry.
  assert.deepEqual(besideWell(rests, 'donor east').map((row) => [row.allele, row.wells, row.there?.times ?? null]), [
    ['IGHV3-7*03', 2, 60], ['IGHV1-2*04', 3, 10], ['IGHV4-4*02', 1, null], ['IGHV5-51*03', 0, null]]);
  assert.deepEqual(besideWell(rests, 'donor alone').map((row) => [row.allele, row.there?.times ?? null]), [
    ['IGHV4-4*02', 17.6], ['IGHV1-2*04', 2], ['IGHV3-7*03', null], ['IGHV5-51*03', null]]);
  // Read again, the alleles replace what was read before.
  marked.addSpillEvidence(await readTable(new Blob([`${restsColumns.join('\t')}\n`])));
  assert.equal(marked.wells.get(43).spill.rests, undefined);
  assert.deepEqual(marked.wells.get(43).took, { reads: 40, alleles: 1 });

  // An arrow between neighbours is straight and ends at the edge of the
  // well; over wells that lie between it bows.
  const near = arrowBetween([100, 146], [100, 100], 18, 46);
  assert.equal(near.line, 'M100 137.9L100 126');
  assert.ok(near.head.startsWith('M100 117'));
  const far = arrowBetween([100, 100], [422, 100], 18, 46);
  assert.match(far.line, /^M108\.1 100Q[\d.]+ [\d.]+ [\d.]+ [\d.]+$/);
  // The bow lifts the line off the row of wells.
  assert.ok(Number(far.line.split('Q')[1].split(' ')[1]) < 80);
});

test('all the rows of a table are excluded or brought back at once', () => {
  const choice = { donors: ['D01'], alleles: ['IGHV1-2*02'] };
  // Excluding several adds those that were not out, once each.
  const out = withNames(choice, 'alleles', ['IGHV1-2*02', 'IGHV1-2*04', 'IGHV3-7*01'], true);
  assert.deepEqual(out, { donors: ['D01'], alleles: ['IGHV1-2*02', 'IGHV1-2*04', 'IGHV3-7*01'] });
  // Bringing some back leaves the others out, and the donors as they were.
  assert.deepEqual(withNames(out, 'alleles', ['IGHV1-2*02', 'IGHV3-7*01'], false), { donors: ['D01'], alleles: ['IGHV1-2*04'] });
  assert.deepEqual(withNames(out, 'alleles', [], false), out);
  // The tick above a column says how its rows stand.
  const isOut = (name) => out.alleles.includes(name);
  assert.equal(includedOf(['IGHV1-2*02', 'IGHV1-2*04'], isOut), 'none');
  assert.equal(includedOf(['IGHV1-2*02', 'IGHV5-51*01'], isOut), 'some');
  assert.equal(includedOf(['IGHV5-51*01'], isOut), 'all');
  assert.equal(includedOf([], isOut), 'all');
});
