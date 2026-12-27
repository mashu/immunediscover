// The parts of the page behind what it shows, under node: its state
// (state.js), the steps of the analysis (steps.js), running them
// (workflow.js) with the program compiled to WebAssembly, keeping
// analyses (keeping.js), and the words the views show.
//
//   node --test web/test/
//
// Needs web/bin/immunediscover.wasm (scripts/web-app.sh build).

import assert from 'node:assert/strict';
import { readFile, readdir } from 'node:fs/promises';
import { test } from 'node:test';

import { analysisStatus } from '../js/analysisview.js';
import { runHint } from '../js/benchview.js';
import { loadBuiltIn } from '../js/database.js';
import { FROM_DATABASE } from '../js/files.js';
import { Engine, ONE_THREAD } from '../js/engine.js';
import { nothing, withNames } from '../js/excluded.js';
import { Keeping, namedNow } from '../js/keeping.js';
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
  page.bring(page.builtIn.files.map(({ path, blob }) => ({ path, blob, from: FROM_DATABASE })));
  page.analysis.addFiles(await exampleFiles(), 'example');
  suggestInputs(page.analysis);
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
  const { analysis } = page;
  assert.deepEqual([analysis.running, analysis.busy], [null, false]);
  const answer = await analysis.whileRunning('demultiplex', async () => {
    assert.deepEqual([analysis.running, analysis.busy], ['demultiplex', true]);
    return 7;
  });
  assert.equal(answer, 7);
  assert.deepEqual([analysis.running, analysis.busy], [null, false]);
  await assert.rejects(analysis.whileRunning('exact', async () => { throw new Error('no program'); }), /no program/);
  assert.deepEqual([analysis.running, analysis.busy], [null, false]);
  assert.throws(() => { analysis.running = 'exact'; }, TypeError);
});

test('the form of a step is made once, with the name of the plate in front of its results', async () => {
  const page = newPage();
  const { analysis } = page;
  const state = analysis.runOf('demultiplex');
  assert.equal(analysis.runOf('demultiplex'), state);
  assert.deepEqual([state.values.output, state.status, analysis.isDone('demultiplex')], ['reads-by-donor.tsv', 'idle', false]);
  // What the page sets for the step is in the form.
  const array = analysis.commandOf('demultiplex').arguments.find((argument) => argument.long === 'forward-array-index').id;
  assert.equal(state.values[array], 'auto');

  namePlate(analysis, 'plate7');
  assert.equal(analysis.name, 'plate7');
  assert.equal(state.values.output, 'plate7-reads-by-donor.tsv');
  // A name typed by hand stays.
  analysis.runOf('exact').values.output = 'mine.tsv';
  namePlate(analysis, 'plate8');
  assert.deepEqual([state.values.output, analysis.runOf('exact').values.output], ['plate8-reads-by-donor.tsv', 'mine.tsv']);
  // A command has a form too.
  assert.ok(analysis.runOf('cmd:analyze genotype').values);
});

test('files are added with where they come from, and another analysis has none of them', async () => {
  const page = newPage();
  const { analysis } = page;
  let changes = 0;
  page.addEventListener('change', () => { changes += 1; });
  assert.deepEqual(analysis.addFiles([new File(['donor\n'], 'indices.tsv')]), ['indices.tsv']);
  assert.deepEqual(analysis.addFiles([]), []);
  assert.equal(changes, 1);
  assert.deepEqual([analysis.files.all.get('indices.tsv').from, analysis.files.all.get('indices.tsv').added], ['you', 1]);
  // What the page brings is there without a change, beside what was added before it came.
  page.bring([{ path: 'IGHV.fasta', blob: new Blob(['>a\nACGT\n']), from: FROM_DATABASE }]);
  assert.deepEqual([[...analysis.files.all.keys()], changes], [['indices.tsv', 'IGHV.fasta'], 1]);

  namePlate(analysis, 'plate7');
  analysis.series.tick('exact', true);
  Object.assign(analysis, { current: 'exact', chose: true, tab: 'tables', shownFile: 'indices.tsv' });
  analysis.plate.metric = 'reads';
  page.put(page.empty());
  const other = page.analysis;
  assert.deepEqual([...other.files.all.keys()], ['IGHV.fasta']);
  assert.deepEqual([other.runs.size, other.name, other.current, other.chose, other.tab, other.shownFile], [0, '', STEPS[0].id, false, 'summary', null]);
  assert.deepEqual([other.series.chosen.size, other.plate.metric], [0, null]);
  // What is added to the one before is no change of the page.
  analysis.addFiles([new File(['reads'], 'late.fastq')]);
  assert.deepEqual([changes, other.files.has('late.fastq'), analysis.name], [1, false, 'plate7']);
});

test('the page counts as busy while something is fetched for it, until it is there or given up', async () => {
  const page = newPage();
  const { analysis } = page;
  assert.equal(page.loading, null);
  const fetched = page.whileLoading('Opening the analysis', async () => 7);
  assert.deepEqual([page.loading.said, page.busy, analysis.busy], ['Opening the analysis', true, false]);
  assert.equal(await fetched, 7);
  assert.deepEqual([page.loading, page.busy], [null, false]);
  await assert.rejects(page.whileLoading('Opening the analysis', async () => { throw new Error('no answer'); }), /no answer/);
  assert.equal(page.loading, null);

  // Given up, the page is free at once, also where the work itself still goes on.
  let raised = null;
  const never = page.whileLoading('Opening the analysis', (signal) => {
    raised = signal;
    return new Promise(() => {});
  });
  page.loading.giveUp();
  assert.equal(await never, null);
  assert.deepEqual([raised.aborted, page.loading, page.busy], [true, null, false]);
});

test('the page begins at the step its files are for, until one is chosen', async () => {
  const page = await examplePage();
  const { analysis } = page;
  assert.ok(isReady(analysis, 'demultiplex'));
  assert.equal(analysis.runOf('demultiplex').values.reads, 'plate.fastq.gz');
  assert.equal(analysis.runOf('demultiplex').values.indices, 'indices.tsv');
  assert.equal(isReady(analysis, 'genotype'), false);
  beginWhereTheFilesAre(analysis);
  assert.deepEqual([analysis.current, analysis.tab], ['demultiplex', 'messages']);

  // Not while a step runs, nor on the list of commands, nor once a step was chosen by hand.
  analysis.current = 'exact';
  await analysis.whileRunning('cmd:analyze genotype', async () => beginWhereTheFilesAre(analysis));
  assert.equal(analysis.current, 'exact');
  analysis.current = COMMANDS;
  beginWhereTheFilesAre(analysis);
  assert.equal(analysis.current, COMMANDS);
  analysis.current = 'exact';
  analysis.chose = true;
  beginWhereTheFilesAre(analysis);
  assert.equal(analysis.current, 'exact');
});

test('a step runs with the page marked as running it, and the page shows what it wrote', async () => {
  const page = await examplePage();
  const { analysis } = page;
  const view = viewStub(page);
  const workflow = new Workflow(page, engine, view, new Keeping(page, view));
  await workflow.learnUsualValues();
  assert.ok(page.usual.get('alleles').size > 0);

  await workflow.run('demultiplex');
  const state = analysis.runOf('demultiplex');
  assert.equal(state.status, 'done', state.said);
  assert.equal(analysis.busy, false);
  // While it ran, the page showed it running, on the tab of its messages.
  const first = view.drawn.find((drawn) => drawn.part === 'all');
  assert.equal(first.running, 'demultiplex');
  assert.ok(view.drawn.some((drawn) => drawn.part === 'threads'));
  // Once it ended: its summary, its result, and on the plate the reads of every well.
  const result = resultPath(analysis, 'demultiplex');
  assert.equal(result, 'reads-by-donor.tsv.gz');
  assert.ok(state.produced.includes(result));
  assert.deepEqual([analysis.tab, analysis.shownFile, analysis.plate.metric, analysis.plate.animate], ['summary', result, 'reads', false]);
  assert.equal(analysis.files.all.get(LOG_FILE).from, 'log');
  assert.ok(analysis.model.counted && analysis.model.wells.size > 0);
  // The step after it is given what it passes on.
  assert.equal(passedOn(analysis, 'demultiplex'), result);
  assert.equal(analysis.runOf('exact').values.tsv, result);

  // Put on the page again later: the same file and view of the plate.
  Object.assign(analysis, { current: 'demultiplex', shownFile: null });
  analysis.plate.metric = null;
  showWritten(analysis);
  assert.deepEqual([analysis.shownFile, analysis.plate.metric], [result, 'reads']);

  // The ticked steps run one after the other, marked as running only while they do.
  analysis.series.tick('exact', true);
  await workflow.runSeries();
  assert.deepEqual(analysis.series.outcome, { kind: 'done' }, analysis.runOf('exact').said);
  assert.deepEqual([analysis.series.running, analysis.busy, analysis.isDone('exact')], [false, false, true]);
  assert.deepEqual(seriesSaid(analysis.series), { text: 'The ticked step is done.', bad: false });

  // A step that ends with an error says why, and shows its messages.
  const genotype = analysis.runOf('genotype');
  // The index sheet, chosen by hand where the alleles per donor belong.
  genotype.values.input = 'indices.tsv';
  genotype.picked.add('input');
  await workflow.run('genotype');
  assert.equal(genotype.status, 'failed');
  assert.ok(genotype.error);
  assert.deepEqual([analysis.tab, analysis.busy], ['messages', false]);
});

test('an analysis is kept after a change, begun anew, opened again and deleted', async () => {
  const page = newPage();
  const view = viewStub(page);
  const keeping = new Keeping(page, view);
  keeping.keepIn(new MemoryFolder());
  // An empty page is no analysis.
  await keeping.keepNow();
  assert.equal(page.analysis.id, null);

  page.analysis.addFiles([new File(['donor\tforward_index\treverse_index\nD1\tACGT\tTTGA\n'], 'indices.tsv')]);
  namePlate(page.analysis, 'plate7');
  await keeping.keepNow();
  const { id } = page.analysis;
  assert.ok(id);
  assert.deepEqual([page.analysis.beingKept, page.analysis.notKept], [false, null]);
  // While it was written, the box of the analysis said so.
  assert.ok(view.drawn.filter((drawn) => drawn.part === 'analysis').length >= 2);
  assert.deepEqual((await keeping.kept.list()).map((entry) => [entry.id, entry.name]), [[id, 'plate7']]);

  await keeping.newAnalysis();
  assert.deepEqual([page.analysis.id, page.analysis.files.has('indices.tsv'), page.analysis.name], [null, false, '']);
  assert.deepEqual(keeping.others.map((entry) => entry.id), [id]);

  assert.equal(await keeping.openAnalysis(id), true);
  assert.deepEqual([page.analysis.id, page.analysis.name, page.analysis.files.has('indices.tsv'), keeping.others], [id, 'plate7', true, []]);
  assert.equal(page.analysis.runOf('demultiplex').values.output, 'plate7-reads-by-donor.tsv');

  // Nothing is kept while a step runs; the next change keeps it.
  namePlate(page.analysis, 'plate8');
  await page.analysis.whileRunning('demultiplex', async () => keeping.keepSoon());
  await pause(600);
  assert.equal((await keeping.kept.list())[0].name, 'plate7');
  keeping.keepSoon();
  await pause(600);
  assert.equal((await keeping.kept.list())[0].name, 'plate8');

  // An analysis that cannot be opened says so, and the page stays as it is.
  const { kept } = keeping;
  kept.read = async () => { throw new Error('gone'); };
  assert.equal(await keeping.openAnalysis('another'), false);
  assert.equal(keeping.unopened, 'The analysis could not be opened: gone.');
  assert.equal(page.analysis.id, id);
  delete kept.read;

  await keeping.deleteAnalysis();
  assert.deepEqual([page.analysis.id, page.analysis.name, await keeping.kept.list()], [null, '', []]);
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
  const { analysis } = page;
  const tsv = analysis.commandOf('exact').arguments.find((argument) => argument.id === 'tsv');
  assert.equal(runHint(analysis, 'exact', [tsv]), 'Still needed: Reads by donor.');
  assert.equal(runHint(analysis, 'exact', []), '');
  assert.equal(runHint(analysis, 'exact', [tsv], true), 'Another step is running.');
  // A ticked step that reads what a ticked step before it writes runs after it.
  analysis.series.tick('demultiplex', true);
  analysis.series.tick('exact', true);
  assert.equal(runHint(analysis, 'exact', [tsv]), 'Runs after “Split reads into donors” when the ticked steps are run.');

  // The tabs of a step or command whose last run left `status` and wrote `files`.
  const tabs = (key, status, files, excludable) => {
    const state = Object.assign(analysis.runOf(key), { status, produced: files });
    analysis.files.write(files.map((path) => ({ path, blob: new Blob(['a']) })), key);
    return tabsOf(analysis, key, state, excludable);
  };
  assert.deepEqual(tabs('demultiplex', 'done', ['a.tsv'], true), ['summary', 'tables', 'excluded', 'messages']);
  assert.deepEqual(tabs('demultiplex', 'idle', [], false), ['messages']);
  assert.deepEqual(tabs('cmd:analyze genotype', 'done', ['a.tsv'], false), ['tables', 'messages']);
  // A file of the same name that somebody added is no result of the command.
  analysis.files.remove('a.tsv');
  analysis.addFiles([new File(['a'], 'a.tsv')], 'you');
  assert.deepEqual(tabsOf(analysis, 'cmd:analyze genotype', analysis.runOf('cmd:analyze genotype'), false), ['messages']);
  Object.assign(analysis, { shownFile: 'a.tsv', tab: 'tables' });
  assert.deepEqual(tabs('demultiplex', 'failed', [], false), ['tables', 'messages']);
});

test('the box of the analysis says whether and where it is kept, and the header on how many threads steps run', () => {
  const served = 'workdir/';
  const analysis = (more) => ({ id: '2026-03-09-141502-k3x9qa', beingKept: false, notKept: null, changedElsewhere: null, ...more });
  assert.equal(analysisStatus(analysis({ id: null }), null), 'Will be kept on this computer once it has files.');
  assert.equal(analysisStatus(analysis({ id: null }), served), 'Once it has files, the analysis is kept in workdir/, on the computer that serves this page.');
  assert.equal(analysisStatus(analysis(), null), 'Kept on this computer. It is here again when you come back.');
  assert.equal(analysisStatus(analysis(), served), 'Kept in workdir/, on the computer that serves this page. Every browser that opens this page finds it there.');
  assert.equal(analysisStatus(analysis({ beingKept: true }), null), 'Being kept on this computer…');
  assert.equal(analysisStatus(analysis({ notKept: 'the disk is full.' }), null), 'Not kept: the disk is full. The next change tries again.');
  assert.equal(analysisStatus(analysis({ notKept: 'another tab changed it', changedElsewhere: 'changed' }), null), 'Not kept: another tab changed it. Keep what is on this page as a new analysis, or open the kept one again.');
  assert.equal(analysisStatus(analysis({ notKept: 'another tab deleted it', changedElsewhere: 'deleted' }), null), 'Not kept: another tab deleted it. Keep what is on this page as a new analysis to have it kept.');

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

test('every constant of another module that a module names is imported there', async () => {
  // `main.js` runs in a browser only: a name it lacks is found by nobody but the visitor.
  const folder = new URL('../js/', import.meta.url);
  const names = (await readdir(folder)).filter((name) => name.endsWith('.js'));
  const code = new Map(await Promise.all(names.map(async (name) => [name, (await readFile(new URL(name, folder), 'utf8')).replace(/\/\*[\s\S]*?\*\/|\/\/.*$/gm, '')])));
  const exported = new Set([...code.values()].flatMap((text) => [...text.matchAll(/export const ([A-Z][A-Z_\d]+)\b/g)].map((match) => match[1])));
  assert.ok(exported.size > 20, String(exported.size));
  const missing = [];
  for (const [name, text] of code) {
    const known = new Set([
      ...[...text.matchAll(/import \{([^}]*)\}/g)].flatMap((match) => match[1].split(',').map((one) => one.trim().split(' as ').at(-1))),
      ...[...text.matchAll(/const ([A-Z][A-Z_\d]+)\b/g)].map((match) => match[1]),
    ]);
    const plain = text.replace(/import \{[^}]*\}[^;]*;/g, '').replace(/'(?:[^'\\\n]|\\.)*'/g, "''");
    for (const [, used] of plain.matchAll(/(?<![.\w$])([A-Z][A-Z_\d]+)\b(?!\s*:)/g)) if (exported.has(used) && !known.has(used)) missing.push(`${name}: ${used}`);
  }
  assert.deepEqual([...new Set(missing)], []);
});

test('what was entered in a form of an earlier version is kept under the names of the options now', () => {
  assert.deepEqual(namedNow({ case_pattern: '^D', min_count: '3' }), { donor_pattern: '^D', min_count: '3' });
  assert.deepEqual(namedNow({ min_cases: '2', case_column: 'name' }), { min_donors: '2', donor_column: 'name' });
  assert.deepEqual(namedNow(undefined), {});
});
