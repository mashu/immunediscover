// The parts of the page behind what it shows, under node: its state
// (state.js), the steps of the analysis (steps.js), running them
// (workflow.js) with the program compiled to WebAssembly, keeping
// analyses (keeping.js), and the words the views show.
//
//   node --test web/test/
//
// Needs web/bin/immunediscover.wasm (scripts/web-app.sh build).

import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import { test } from 'node:test';

import { analysisStatus } from '../js/analysisview.js';
import { runHint } from '../js/benchview.js';
import { FROM_DATABASE, loadBuiltIn } from '../js/database.js';
import { Engine, ONE_THREAD } from '../js/engine.js';
import { nothing, withNames } from '../js/excluded.js';
import { Keeping } from '../js/keeping.js';
import { MemoryFolder } from '../js/kept.js';
import { ofPage } from '../js/latest.js';
import { STEPS, stepById } from '../js/pipeline.js';
import { seriesSaid, stepNote } from '../js/railview.js';
import { tabsOf } from '../js/resultsview.js';
import { LOG_FILE } from '../js/runs.js';
import { COMMANDS, PageState, Series } from '../js/state.js';
import { beginWhereTheFilesAre, isReady, namePlate, passedOn, resultPath, showWritten, suggestInputs } from '../js/steps.js';
import { threadsNote } from '../js/view.js';
import { Workflow } from '../js/workflow.js';
import { NodeEngine, viewStub } from './node-engine.mjs';

const here = new URL('..', import.meta.url);
const engine = await NodeEngine.load();
const spec = await engine.describe();
const pause = (milliseconds) => new Promise((resolve) => setTimeout(resolve, milliseconds));
// The page draws the messages of a running step once per frame.
globalThis.requestAnimationFrame ??= (draw) => setTimeout(draw, 0);

function newPage() {
  const page = new PageState();
  page.spec = spec;
  return page;
}

const exampleFiles = () => Promise.all(['plate.fastq.gz', 'indices.tsv'].map(async (name) => new File([await readFile(new URL(`example/${name}`, here))], name)));

const fromDisk = async (address) => {
  try {
    const bytes = await readFile(new URL(address, here));
    return { ok: true, blob: async () => new Blob([bytes]), json: async () => JSON.parse(bytes.toString()) };
  } catch {
    return { ok: false };
  }
};

/** The page with the example plate and the alleles that come with the page, as main.js adds them. */
async function examplePage() {
  const page = newPage();
  page.builtIn = await loadBuiltIn(fromDisk);
  for (const { path, blob } of page.builtIn.files) page.files.all.set(path, { blob, from: FROM_DATABASE, added: ++page.files.count });
  page.addFiles(await exampleFiles(), 'example');
  suggestInputs(page);
  return page;
}

test('the ticked steps are marked as running while they run, however the run ends', async () => {
  const series = new Series(['exact']);
  series.outcome = { kind: 'failed', step: 'exact' };
  // A tick changed: how the last run ended is old news.
  series.tick('alleles', true);
  assert.equal(series.outcome, null);
  assert.deepEqual([...series.chosen], ['exact', 'alleles']);
  series.tick('exact', false);
  assert.deepEqual([...series.chosen], ['alleles']);

  let during = null;
  await series.run(['exact', 'alleles'], async () => {
    during = series.running;
    series.at = 1;
    return null;
  });
  assert.equal(during, true);
  assert.equal(series.running, false);
  assert.deepEqual([series.order, series.at, series.outcome], [['exact', 'alleles'], 1, { kind: 'done' }]);

  await series.run(['exact'], async () => ({ kind: 'stopped', step: 'exact' }));
  assert.deepEqual([series.at, series.outcome], [0, { kind: 'stopped', step: 'exact' }]);

  // A run that breaks off takes the mark off too.
  await assert.rejects(series.run(['exact'], async () => { throw new Error('broke'); }), /broke/);
  assert.equal(series.running, false);
  assert.equal(series.outcome, null);
  // Nobody sets the mark by hand.
  assert.throws(() => { series.running = true; }, TypeError);
});

test('the page is marked as running a step while it runs, however the run ends', async () => {
  const page = newPage();
  assert.deepEqual([page.running, page.busy], [null, false]);
  const answer = await page.whileRunning('demultiplex', async () => {
    assert.deepEqual([page.running, page.busy], ['demultiplex', true]);
    return 7;
  });
  assert.equal(answer, 7);
  assert.deepEqual([page.running, page.busy], [null, false]);
  await assert.rejects(page.whileRunning('exact', async () => { throw new Error('no program'); }), /no program/);
  assert.deepEqual([page.running, page.busy], [null, false]);
  assert.throws(() => { page.running = 'exact'; }, TypeError);
});

test('the form of a step is made once, with the name of the plate in front of its results', async () => {
  const page = newPage();
  const state = page.runOf('demultiplex');
  assert.equal(page.runOf('demultiplex'), state);
  assert.deepEqual([state.values.output, state.status, page.isDone('demultiplex')], ['reads-by-donor.tsv', 'idle', false]);
  // What the page sets for the step is in the form.
  const array = page.commandOf('demultiplex').arguments.find((argument) => argument.long === 'forward-array-index').id;
  assert.equal(state.values[array], 'auto');

  namePlate(page, 'plate7');
  assert.equal(page.name, 'plate7');
  assert.equal(state.values.output, 'plate7-reads-by-donor.tsv');
  // A name typed by hand stays.
  page.runOf('exact').values.output = 'mine.tsv';
  namePlate(page, 'plate8');
  assert.deepEqual([state.values.output, page.runOf('exact').values.output], ['plate8-reads-by-donor.tsv', 'mine.tsv']);
  // A command has a form too.
  assert.ok(page.runOf('cmd:analyze genotype').values);
});

test('files are added with where they come from, and an analysis is taken off the page', async () => {
  const page = newPage();
  let changes = 0;
  page.files.addEventListener('change', () => { changes += 1; });
  assert.deepEqual(page.addFiles([new File(['case\n'], 'indices.tsv')]), ['indices.tsv']);
  assert.deepEqual(page.addFiles([]), []);
  assert.equal(changes, 1);
  assert.deepEqual([page.files.all.get('indices.tsv').from, page.files.all.get('indices.tsv').added], ['you', 1]);
  page.files.all.set('IGHV.fasta', { blob: new Blob(['>a\nACGT\n']), from: FROM_DATABASE, added: ++page.files.count });

  namePlate(page, 'plate7');
  page.series.tick('exact', true);
  Object.assign(page, { current: 'exact', chose: true, tab: 'tables', shownFile: 'indices.tsv' });
  page.plate.metric = 'reads';
  page.clear([FROM_DATABASE]);
  assert.deepEqual([...page.files.all.keys()], ['IGHV.fasta']);
  assert.deepEqual([page.runs.size, page.name, page.current, page.chose, page.tab, page.shownFile], [0, '', STEPS[0].id, false, 'summary', null]);
  assert.deepEqual([page.series.chosen.size, page.plate.metric], [0, null]);
});

test('the page begins at the step its files are for, until one is chosen', async () => {
  const page = await examplePage();
  assert.ok(isReady(page, 'demultiplex'));
  assert.equal(page.runOf('demultiplex').values.reads, 'plate.fastq.gz');
  assert.equal(page.runOf('demultiplex').values.indices, 'indices.tsv');
  assert.equal(isReady(page, 'genotype'), false);
  beginWhereTheFilesAre(page);
  assert.deepEqual([page.current, page.tab], ['demultiplex', 'messages']);

  // Not while a step runs, nor on the list of commands, nor once a step was chosen by hand.
  page.current = 'exact';
  await page.whileRunning('cmd:analyze genotype', async () => beginWhereTheFilesAre(page));
  assert.equal(page.current, 'exact');
  page.current = COMMANDS;
  beginWhereTheFilesAre(page);
  assert.equal(page.current, COMMANDS);
  page.current = 'exact';
  page.chose = true;
  beginWhereTheFilesAre(page);
  assert.equal(page.current, 'exact');
});

test('a step runs with the page marked as running it, and the page shows what it wrote', async () => {
  const page = await examplePage();
  const view = viewStub(page);
  const workflow = new Workflow(page, engine, view, new Keeping(page, view));
  await workflow.learnUsualValues();
  assert.ok(page.usual.get('alleles').size > 0);

  await workflow.run('demultiplex');
  const state = page.runOf('demultiplex');
  assert.equal(state.status, 'done', state.said);
  assert.equal(page.busy, false);
  // While it ran, the page showed it running, on the tab of its messages.
  const first = view.drawn.find((drawn) => drawn.part === 'all');
  assert.equal(first.running, 'demultiplex');
  assert.ok(view.drawn.some((drawn) => drawn.part === 'threads'));
  // Once it ended: its summary, its result, and on the plate the reads of every well.
  const result = resultPath(page, 'demultiplex');
  assert.equal(result, 'reads-by-donor.tsv.gz');
  assert.ok(state.produced.includes(result));
  assert.deepEqual([page.tab, page.shownFile, page.plate.metric, page.plate.animate], ['summary', result, 'reads', false]);
  assert.equal(page.files.all.get(LOG_FILE).from, 'log');
  assert.ok(page.model.counted && page.model.wells.size > 0);
  // The step after it is given what it passes on.
  assert.equal(passedOn(page, 'demultiplex'), result);
  assert.equal(page.runOf('exact').values.tsv, result);

  // Put on the page again later: the same file and view of the plate.
  Object.assign(page, { current: 'demultiplex', shownFile: null });
  page.plate.metric = null;
  showWritten(page);
  assert.deepEqual([page.shownFile, page.plate.metric], [result, 'reads']);

  // The ticked steps run one after the other, marked as running only while they do.
  page.series.tick('exact', true);
  await workflow.runSeries();
  assert.deepEqual(page.series.outcome, { kind: 'done' }, page.runOf('exact').said);
  assert.deepEqual([page.series.running, page.busy, page.isDone('exact')], [false, false, true]);
  assert.deepEqual(seriesSaid(page.series), { text: 'The ticked step is done.', bad: false });

  // A step that ends with an error says why, and shows its messages.
  const genotype = page.runOf('genotype');
  // The index sheet, chosen by hand where the alleles per donor belong.
  genotype.values.input = 'indices.tsv';
  genotype.picked.add('input');
  await workflow.run('genotype');
  assert.equal(genotype.status, 'failed');
  assert.ok(genotype.error);
  assert.deepEqual([page.tab, page.busy], ['messages', false]);
});

test('an analysis is kept after a change, begun anew, opened again and deleted', async () => {
  const page = newPage();
  const view = viewStub(page);
  const keeping = new Keeping(page, view);
  keeping.keepIn(new MemoryFolder());
  // An empty page is no analysis.
  await keeping.keepNow();
  assert.equal(keeping.analysis, null);

  page.addFiles([new File(['case\tforward_index\treverse_index\nD1\tACGT\tTTGA\n'], 'indices.tsv')]);
  namePlate(page, 'plate7');
  await keeping.keepNow();
  const id = keeping.analysis?.id;
  assert.ok(id);
  assert.deepEqual([keeping.keeping, keeping.notKept], [false, null]);
  // While it was written, the box of the analysis said so.
  assert.ok(view.drawn.filter((drawn) => drawn.part === 'analysis').length >= 2);
  assert.deepEqual((await keeping.kept.list()).map((entry) => [entry.id, entry.name]), [[id, 'plate7']]);

  await keeping.newAnalysis();
  assert.deepEqual([keeping.analysis, page.files.has('indices.tsv'), page.name], [null, false, '']);
  assert.deepEqual(keeping.others.map((entry) => entry.id), [id]);

  assert.equal(await keeping.openAnalysis(id), true);
  assert.deepEqual([keeping.analysis.id, page.name, page.files.has('indices.tsv'), keeping.others], [id, 'plate7', true, []]);
  assert.equal(page.runOf('demultiplex').values.output, 'plate7-reads-by-donor.tsv');

  // Nothing is kept while a step runs; the next change keeps it.
  namePlate(page, 'plate8');
  await page.whileRunning('demultiplex', async () => keeping.keepSoon());
  await pause(600);
  assert.equal((await keeping.kept.list())[0].name, 'plate7');
  keeping.keepSoon();
  await pause(600);
  assert.equal((await keeping.kept.list())[0].name, 'plate8');

  // An analysis that cannot be opened says so, and the page stays as it is.
  const { kept } = keeping;
  kept.open = async () => { throw new Error('gone'); };
  assert.equal(await keeping.openAnalysis('another'), false);
  assert.equal(keeping.unopened, 'The analysis could not be opened: gone.');
  assert.equal(keeping.analysis.id, id);
  delete kept.open;

  await keeping.deleteAnalysis();
  assert.deepEqual([keeping.analysis, page.name, await keeping.kept.list()], [null, '', []]);
});

test('the list of steps says how each stands, and how the ticked steps ended', () => {
  const merge = stepById('merge');
  const demultiplex = stepById('demultiplex');
  const state = (more) => ({ status: 'idle', seconds: null, tooFew: null, excluded: nothing(), ...more });
  assert.equal(stepNote(demultiplex, state({ status: 'done', seconds: 2 }), true), 'out of date: run it again');
  assert.equal(stepNote(demultiplex, state({ status: 'done', seconds: 2, tooFew: { share: 0.2 } }), false), 'failed: only 20 % came through');
  assert.equal(stepNote(demultiplex, state({ status: 'done', seconds: 3.21 }), false), 'done in 3.2 s');
  assert.equal(stepNote(demultiplex, state({ status: 'done', seconds: 12.6, excluded: withNames(nothing(), 'donors', ['D1', 'D2'], true) }), false), 'done in 13 s, 2 excluded');
  assert.equal(stepNote(merge, state(), false), 'only for paired-end runs');
  assert.equal(stepNote(demultiplex, state(), false), 'not run yet');
  assert.equal(stepNote(demultiplex, state({ status: 'failed' }), false), 'stopped with an error');
  assert.equal(stepNote(demultiplex, state({ status: 'running' }), false), 'running');

  const said = (outcome, order = ['demultiplex']) => seriesSaid({ outcome, order });
  assert.equal(said(null), null);
  assert.deepEqual(said({ kind: 'done' }, ['demultiplex', 'exact', 'alleles']), { text: 'The 3 ticked steps are done. Open a step to see its results.', bad: false });
  assert.deepEqual(said({ kind: 'stopped', step: 'exact' }), { text: 'Stopped at “Count known alleles”. The steps after it were not run.', bad: false });
  assert.deepEqual(said({ kind: 'lacking', step: 'exact' }), { text: 'Stopped before “Count known alleles”: it lacks something it needs. The steps after it were not run.', bad: true });
  assert.deepEqual(said({ kind: 'few', step: 'demultiplex', share: 0.3, what: 'of the reads came through' }), { text: 'Stopped at “Split reads into donors”: only 30 % of the reads came through. The steps after it were not run.', bad: true });
  assert.deepEqual(said({ kind: 'failed', step: 'exact' }), { text: 'Stopped at “Count known alleles”: the step ended with an error. The steps after it were not run.', bad: true });
});

test('the form says what keeps a step from running, and the results which tabs they have', () => {
  const page = newPage();
  const tsv = page.commandOf('exact').arguments.find((argument) => argument.id === 'tsv');
  assert.equal(runHint(page, 'exact', [tsv]), 'Still needed: Reads by donor.');
  assert.equal(runHint(page, 'exact', []), '');
  assert.equal(runHint(page, 'exact', [tsv], true), 'Another step is running.');
  // A ticked step that reads what a ticked step before it writes runs after it.
  page.series.tick('demultiplex', true);
  page.series.tick('exact', true);
  assert.equal(runHint(page, 'exact', [tsv]), 'Runs after “Split reads into donors” when the ticked steps are run.');

  const run = (more) => ({ status: 'idle', produced: [], excluded: nothing(), ...more });
  assert.deepEqual(tabsOf(page, 'demultiplex', run({ status: 'done', produced: ['a.tsv'] }), true), ['summary', 'tables', 'excluded', 'messages']);
  assert.deepEqual(tabsOf(page, 'demultiplex', run(), false), ['messages']);
  assert.deepEqual(tabsOf(page, 'cmd:analyze genotype', run({ status: 'done', produced: ['a.tsv'] }), false), ['tables', 'messages']);
  Object.assign(page, { shownFile: 'a.tsv', tab: 'tables' });
  assert.deepEqual(tabsOf(page, 'demultiplex', run({ status: 'failed' }), false), ['tables', 'messages']);
});

test('the box of the analysis says whether and where it is kept, and the header on how many threads steps run', () => {
  const served = 'workdir/';
  assert.equal(analysisStatus({ keptIn: null, analysis: null }), 'Will be kept on this computer once it has files.');
  assert.equal(analysisStatus({ keptIn: served, analysis: null }), 'Once it has files, the analysis is kept in workdir/, on the computer that serves this page.');
  assert.equal(analysisStatus({ keptIn: null, analysis: {} }), 'Kept on this computer. It is here again when you come back.');
  assert.equal(analysisStatus({ keptIn: served, analysis: {} }), 'Kept in workdir/, on the computer that serves this page. Every browser that opens this page finds it there.');
  assert.equal(analysisStatus({ keptIn: null, analysis: {}, keeping: true }), 'Being kept on this computer…');
  assert.equal(analysisStatus({ keptIn: null, analysis: {}, notKept: 'the disk is full.' }), 'Not kept: the disk is full. The next change tries again.');
  assert.equal(analysisStatus({ analysis: {}, notKept: 'another tab changed it', changedElsewhere: 'changed' }), 'Not kept: another tab changed it. Keep what is on this page as a new analysis, or open the kept one again.');
  assert.equal(analysisStatus({ analysis: {}, notKept: 'another tab deleted it', changedElsewhere: 'deleted' }), 'Not kept: another tab deleted it. Keep what is on this page as a new analysis to have it kept.');

  assert.equal(threadsNote({ threads: 4, why: null }).title, '4 threads');
  assert.match(threadsNote({ threads: 4, why: null }).text, /spread over the 4 cores of this computer/);
  assert.deepEqual(threadsNote({ threads: 1, why: 'no-build' }), { title: 'Long steps run on one core', text: ONE_THREAD['no-build'] });
});

test('a run on several threads ends when a thread breaks off or the run is stopped before the threads are ready', { timeout: 10000 }, async () => {
  // The smallest program there is, and workers that stand in for those of the page.
  const empty = 'data:application/wasm;base64,AGFzbQEAAAA=';
  const engineWith = (helper) => {
    const engine = new Engine({ single: empty, threaded: empty });
    engine.threaded = engine.single.then(({ module }) => ({ module, memory: { initial: 1, maximum: 1 } }));
    engine.threads = 2;
    engine.newWorker = () => helper(engine);
    return engine;
  };
  // A worker whose script cannot be had: the browser says so once it has tried.
  const missing = engineWith((engine) => ({
    postMessage: () => setTimeout(() => engine.broke('The program could not be started.'), 0),
    terminate: () => {},
  }));
  const broken = await missing.run(['describe'], new Map());
  assert.deepEqual([broken.code, broken.crash, missing.running], [null, 'The program could not be started.', null]);

  // Stopped while the threads get ready: they never are.
  const waiting = engineWith(() => ({ postMessage: () => {}, terminate: () => {} }));
  const run = waiting.run(['describe'], new Map());
  await pause(50);
  waiting.stop();
  const stopped = await run;
  assert.deepEqual([stopped.code, stopped.crash, waiting.running], [null, 'stopped', null]);
});

test('the program and the files that come with the code are found beside the folder of the code', () => {
  // web/js/latest.js -> web/bin/…: in the copy for a web server, the folder of its version.
  assert.equal(ofPage('bin/immunediscover.wasm'), new URL('bin/immunediscover.wasm', here).href);
  assert.equal(ofPage('example/indices.tsv'), new URL('example/indices.tsv', here).href);
});
