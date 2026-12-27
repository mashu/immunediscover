// The analyses of the page and what happens at the same time: another
// analysis is opened while a step runs or rows are sorted, or while the
// one on the page cannot be kept. No analysis may get the results of
// another, and none may be lost without a word.
//
//   node --test web/test/
//
// Needs web/bin/immunediscover.wasm (scripts/web-app.sh build).

import assert from 'node:assert/strict';
import { test } from 'node:test';

import { Keeping } from '../js/keeping.js';
import { Kept, MemoryFolder } from '../js/kept.js';
import { seriesSaid } from '../js/railview.js';
import { PageState } from '../js/state.js';
import { besidePath, excludableOf, namePlate, passedOn, ranWith, resultPath, suggestInputs, writtenFor } from '../js/steps.js';
import { readTable } from '../js/tables.js';
import { Workflow } from '../js/workflow.js';
import { Watched, gate, until } from './meanwhile.mjs';
import { NodeEngine, viewStub } from './node-engine.mjs';

globalThis.requestAnimationFrame ??= (draw) => setTimeout(draw, 0);
// Why an analysis could not be kept is also written to the console of the browser.
console.warn = () => {};

const { module } = await NodeEngine.load();
const spec = await new NodeEngine(module).describe();
const RESULT = 'known-alleles.tsv.gz';
const FULL = 'the storage of this browser is full';

/**
 * A plate of 4 donors and 5 alleles of its own, for the step "Count known
 * alleles": the sequences follow from `seed`, so that a table says by its
 * sequences which plate it was computed from.
 */
function plateOf(seed) {
  let state = seed;
  const next = (below) => {
    state = (state * 48271) % 2147483647;
    return state % below;
  };
  const sequence = (length) => Array.from({ length }, () => 'ACGT'[next(4)]).join('');
  const alleles = Array.from({ length: 5 }, (_, i) => [`IGHV1-${i + 1}*01`, sequence(290)]);
  const reads = Array.from({ length: 200 }, (_, i) => [i % 4 + 1, `D${i % 4 + 1}`, `r${i}`, `${sequence(30)}${alleles[next(5)][1]}CACAGTG${sequence(30)}`].join('\t'));
  return {
    sequences: new Set(alleles.map(([, bases]) => bases)),
    files: () => [
      new File([`well\tdonor\tname\tgenomic_sequence\n${reads.join('\n')}\n`], 'reads.tsv'),
      new File([alleles.map(([name, bases]) => `>${name}\n${bases}\n`).join('')], 'v.fasta'),
    ],
  };
}

const plates = { A: plateOf(11), B: plateOf(29) };

/** A page that keeps its analyses in `folder`, as main.js puts it together. `current` stands for the check of its version. */
function pageOn(folder, current = null) {
  const page = new PageState();
  page.spec = spec;
  const engine = new NodeEngine(module);
  const view = viewStub(page);
  const keeping = new Keeping(page, view);
  // As view.js does: drawing the page after a change has it kept.
  const { all } = view;
  view.all = () => {
    keeping.keepSoon();
    return all();
  };
  const workflow = new Workflow(page, engine, view, keeping, current);
  keeping.keepIn(folder);
  return { page, engine, keeping, workflow };
}

/** Put the files of a plate on the page, and set the step that counts known alleles to them. */
function addPlate({ page }, which) {
  const { analysis } = page;
  analysis.addFiles(plates[which].files(), 'you');
  suggestInputs(analysis);
  const { values, picked } = analysis.runOf('exact');
  Object.assign(values, { tsv: 'reads.tsv', fasta: 'v.fasta', min_count: '1', min_ratio: '0' });
  for (const input of ['tsv', 'fasta']) picked.add(input);
}

/** Of a table of results: the plate it was computed from, by its sequences, and its donors. */
async function whose(blob) {
  const { columns, rows } = await readTable(blob);
  const [sequence, donor] = [columns.indexOf('sequence'), columns.indexOf('donor')];
  const from = Object.keys(plates).filter((which) => rows.some((row) => plates[which].sequences.has(row[sequence])));
  return `${from.join(' and ')}: ${[...new Set(rows.map((row) => row[donor]))].sort().join(' ')}`;
}

const onPage = ({ page }, path = RESULT) => whose(page.analysis.files.blob(path));

/** What is kept in `folder` of the analysis `id`, read by a page that knows nothing yet. */
const keptOf = async (folder, id) => new Kept(folder).open(id);
const keptResult = async (folder, id, path = RESULT) => whose((await keptOf(folder, id)).files.find((file) => file.path === path).blob);

/** Keep an analysis of a plate with the known alleles counted, and the donors `without` excluded; resolves to its name in the folder. */
async function keepPlate(folder, which, without = []) {
  const app = pageOn(folder);
  addPlate(app, which);
  await app.workflow.run('exact');
  for (const donor of without) app.workflow.exclude('exact', 'donors', donor, true);
  await app.workflow.sortExcluded();
  await app.keeping.keepNow();
  return (await app.keeping.kept.list())[0].id;
}

test('a step that is started while another analysis is being opened writes nothing into that one', async () => {
  const folder = new MemoryFolder();
  const id = await keepPlate(folder, 'B');
  assert.equal(await keptResult(folder, id), 'B: D1 D2 D3 D4');

  const files = gate();
  const app = pageOn(new Watched(folder, { read: (name) => (name === 'reads.tsv' ? files.pass() : null) }));
  addPlate(app, 'A');
  await app.keeping.listOthers();
  const opened = app.keeping.openAnalysis(id);
  await until(() => files.reached);
  // The page says that it is opening an analysis: nothing can be started.
  const busy = app.page.busy;
  const program = gate();
  app.engine.before = program.pass;
  const ran = app.workflow.run('exact');
  files.open();
  await opened;
  program.open();
  await ran;
  await app.keeping.keepNow();
  assert.equal(await onPage(app), 'B: D1 D2 D3 D4');
  assert.equal(await keptResult(folder, id), 'B: D1 D2 D3 D4');
  assert.equal(busy, true);
});

test('a step that is started while the page is being put away for a new analysis writes nothing into the new one', async () => {
  const folder = new MemoryFolder();
  const writing = gate();
  const app = pageOn(new Watched(folder, { write: () => writing.pass() }));
  addPlate(app, 'A');
  const kept = app.keeping.keepNow();
  await until(() => writing.reached);
  const begun = app.keeping.newAnalysis();
  const program = gate();
  app.engine.before = program.pass;
  const ran = app.workflow.run('exact');
  writing.open();
  await Promise.all([kept, begun]);
  program.open();
  await ran;
  assert.deepEqual([app.page.analysis.files.has('reads.tsv'), app.page.analysis.files.has(RESULT)], [false, false]);
  assert.equal(app.page.analysis.isDone('exact'), false);
  assert.equal((await app.keeping.kept.list()).length, 1);
});

test('an analysis is not taken off the page while a step waits for the server or for sorted rows', async () => {
  const folder = new MemoryFolder();
  const id = await keepPlate(folder, 'B');

  // The step waits until the server has said which version of the page it has.
  const answer = gate();
  const app = pageOn(folder, { check: async () => { await answer.pass(); return true; } });
  addPlate(app, 'A');
  const ran = app.workflow.run('exact');
  await until(() => answer.reached);
  assert.equal(await app.keeping.openAnalysis(id), false);
  answer.open();
  await ran;
  assert.equal(await onPage(app), 'A: D1 D2 D3 D4');

  // The next step waits until the rows before it are sorted by what is excluded there.
  const sorting = gate();
  app.engine.before = (args) => (args[1] === 'exclude' ? sorting.pass() : Promise.resolve());
  app.workflow.exclude('exact', 'donors', 'D1', true);
  app.page.analysis.runOf('genotype').values.min_count = '1';
  const next = app.workflow.run('genotype');
  await until(() => sorting.reached);
  assert.equal(await app.keeping.openAnalysis(id), false);
  sorting.open();
  await next;
  const genotype = app.page.analysis.runOf('genotype');
  assert.equal(genotype.status, 'done', genotype.said);
  assert.match(await onPage(app, resultPath(app.page.analysis, 'genotype')), /: D2 D3 D4$/);
  assert.equal(await keptResult(folder, id), 'B: D1 D2 D3 D4');
});

test('rows that are being sorted when another analysis is opened never reach that one', async () => {
  const folder = new MemoryFolder();
  const id = await keepPlate(folder, 'B', ['D4']);
  const included = 'known-alleles.included.tsv.gz';
  assert.equal(await keptResult(folder, id, included), 'B: D1 D2 D3');

  const app = pageOn(folder);
  addPlate(app, 'A');
  await app.workflow.run('exact');
  const sorting = gate();
  app.engine.before = (args) => (args[1] === 'exclude' ? sorting.pass() : Promise.resolve());
  app.workflow.exclude('exact', 'donors', 'D1', true);
  const sorted = app.workflow.sortExcluded();
  await until(() => sorting.reached);
  assert.equal(await app.keeping.openAnalysis(id), true);
  sorting.open();
  await sorted;
  await app.keeping.keepNow();
  assert.equal(passedOn(app.page.analysis, 'exact'), included);
  assert.equal(await onPage(app, included), 'B: D1 D2 D3');
  assert.equal(await keptResult(folder, id, included), 'B: D1 D2 D3');

  // What is excluded in the analysis that was put away is kept with it, and its rows are sorted when it is opened again.
  const first = app.keeping.others[0].id;
  assert.equal(await app.keeping.openAnalysis(first), true);
  assert.deepEqual(app.page.analysis.runOf('exact').excluded.donors, ['D1']);
  await until(() => passedOn(app.page.analysis, 'exact') === included);
  assert.equal(await onPage(app, included), 'A: D2 D3 D4');
});

for (const [what, leave] of [['begun', (keeping) => keeping.newAnalysis()], ['opened', (keeping, id) => keeping.openAnalysis(id)]]) {
  test(`an analysis that could not be kept stays on the page when another is ${what}, until that is wanted`, async () => {
    const folder = new MemoryFolder();
    const id = await keepPlate(folder, 'B');
    let isFull = true;
    const app = pageOn(new Watched(folder, { write: () => { if (isFull) throw new Error(FULL); } }));
    addPlate(app, 'A');
    await app.workflow.run('exact');
    await leave(app.keeping, id);
    assert.equal(app.page.analysis.files.has(RESULT), true);
    assert.equal(await onPage(app), 'A: D1 D2 D3 D4');
    // The box of the analysis says what would be lost, and asks.
    assert.equal(app.keeping.question.said, `What was done last in this analysis is not kept: ${FULL}. It is gone once another analysis is on the page.`);
    app.keeping.question.stay();
    assert.equal(app.keeping.question, null);

    // Once there is room it is no question any more.
    await leave(app.keeping, id);
    assert.notEqual(app.keeping.question, null);
    isFull = false;
    await app.keeping.keepNow();
    assert.equal(app.keeping.question, null);
    // Changed again and still not kept, it is given up only by saying so.
    isFull = true;
    app.page.analysis.addFiles([new File(['donor\n'], 'indices.tsv')]);
    await leave(app.keeping, id);
    assert.equal(app.page.analysis.files.has('indices.tsv'), true);
    assert.equal(await app.keeping.question.goOn(), true);
    assert.deepEqual([app.page.analysis.files.has('indices.tsv'), app.page.analysis.files.has(RESULT)], [false, what === 'opened']);
  });
}

test('what a ticked step wrote is kept while the next one runs', async () => {
  const folder = new MemoryFolder();
  const app = pageOn(folder);
  addPlate(app, 'A');
  const program = gate();
  app.engine.before = (args) => (args[1] === 'genotype' ? program.pass() : Promise.resolve());
  app.page.analysis.series.choose(['exact', 'genotype']);
  const ran = app.workflow.runSeries();
  await until(() => program.reached);
  await new Promise((resolve) => setTimeout(resolve, 600));
  // Should the tab be closed now, the result of the first step is there.
  const [kept] = await new Kept(folder).list();
  const steps = kept?.steps;
  program.open();
  await ran;
  assert.deepEqual(steps, ['exact']);
});

test('an analysis that cannot be deleted stays on the page, and one that is only looked at is not written again', async () => {
  const folder = new MemoryFolder();
  const id = await keepPlate(folder, 'B');
  let writes = 0;
  const watched = new Watched(folder, { write: () => { writes += 1; } });
  const app = pageOn(watched);
  assert.equal(await app.keeping.openAnalysis(id), true);
  app.page.analysis.current = 'genotype';
  await app.keeping.keepNow();
  assert.equal(writes, 0);

  watched.remove = async () => { throw new Error('the server of this page does not answer'); };
  await app.keeping.deleteAnalysis();
  assert.equal(app.keeping.unopened, 'The analysis could not be deleted: the server of this page does not answer.');
  assert.equal(await onPage(app), 'B: D1 D2 D3 D4');
});

test('opening an analysis can be given up, and the one on the page stays', async () => {
  const folder = new MemoryFolder();
  const id = await keepPlate(folder, 'B');
  const files = gate();
  const app = pageOn(new Watched(folder, { read: (name) => (name === 'reads.tsv' ? files.pass() : null) }));
  addPlate(app, 'A');
  await app.keeping.listOthers();
  const opened = app.keeping.openAnalysis(id);
  await until(() => files.reached);
  assert.equal(app.page.loading.said, 'Opening the analysis');
  app.page.loading.giveUp();
  assert.equal(await opened, false);
  files.open();
  await app.workflow.run('exact');
  await app.keeping.keepNow();
  assert.equal(await onPage(app), 'A: D1 D2 D3 D4');
  assert.deepEqual((await app.keeping.kept.list()).length, 2);
});

test('the analysis on the page is not taken for the newer one of another browser after opening that was given up', async () => {
  const folder = new MemoryFolder();
  const id = await keepPlate(folder, 'B');
  const app = pageOn(folder);
  await app.keeping.openAnalysis(id);
  // Another browser changes it, and so does this page.
  const other = new Kept(folder);
  const theirs = await other.open(id);
  await other.save(id, { ...theirs.about, name: 'theirs' }, theirs.files.map((file) => ({ ...file, copied: true })));
  app.page.analysis.name = 'ours';
  await app.keeping.keepNow();
  assert.equal(app.page.analysis.changedElsewhere, 'changed');
  // "Open the kept one" says that what was done here is lost; gone on with and then given up, the page still has its own.
  await app.keeping.openAnalysis(id);
  assert.match(app.keeping.question.said, /^What was done last in this analysis is not kept: it was changed in another tab or browser/);
  const { read } = app.keeping.kept;
  app.keeping.kept.read = async (...asked) => {
    const found = await read.apply(app.keeping.kept, asked);
    app.page.loading.giveUp();
    return found;
  };
  assert.equal(await app.keeping.question.goOn(), false);
  assert.equal(app.page.analysis.name, 'ours');
  await app.keeping.keepNow();
  assert.equal((await keptOf(folder, id)).about.name, 'theirs');
  // Gone on with to its end, the page has what is kept, and goes on from there.
  app.keeping.kept.read = read;
  await app.keeping.openAnalysis(id);
  assert.equal(await app.keeping.question.goOn(), true);
  assert.equal(app.page.analysis.name, 'theirs');
  app.page.analysis.name = 'both';
  assert.equal(await app.keeping.keepNow(), true);
  assert.equal((await keptOf(folder, id)).about.name, 'both');
});

test('a step whose rows could not be sorted by what is excluded passes nothing on, and the next step says why', async () => {
  const app = pageOn(new MemoryFolder());
  const { analysis } = app.page;
  addPlate(app, 'A');
  await app.workflow.run('exact');
  const run = app.engine.run.bind(app.engine);
  app.engine.run = (args, ...rest) => (args[1] === 'exclude' ? Promise.resolve({ code: null, crash: 'out of memory', files: [], removed: [] }) : run(args, ...rest));
  app.workflow.exclude('exact', 'donors', 'D1', true);
  analysis.series.choose(['genotype']);
  await app.workflow.runSeries();
  assert.equal(analysis.isDone('genotype'), false);
  assert.equal(passedOn(analysis, 'exact'), null);
  assert.equal(resultPath(analysis, 'exact'), RESULT);
  assert.equal(seriesSaid(analysis.series).text, 'Stopped before “Genotype donors”: “Count known alleles” passes nothing on: its rows could not be sorted by what is excluded there (out of memory). Its tab “Excluded” has a button that tries again. The steps after it were not run.');

  // Sorted once more, the next step reads the donors that are included.
  app.engine.run = run;
  app.workflow.sortAgain('exact');
  analysis.runOf('genotype').values.min_count = '1';
  await app.workflow.runSeries();
  assert.deepEqual(analysis.series.outcome, { kind: 'done' }, analysis.runOf('genotype').said);
  assert.match(await onPage(app, resultPath(app.page.analysis, 'genotype')), /: D2 D3 D4$/);
});

test('ticked steps that are stopped while rows are sorted do not go on with the donors that are excluded', async () => {
  const app = pageOn(new MemoryFolder());
  const { analysis } = app.page;
  addPlate(app, 'A');
  await app.workflow.run('exact');
  app.workflow.exclude('exact', 'donors', 'D1', true);
  const sorting = gate();
  app.engine.before = (args) => (args[1] === 'exclude' ? sorting.pass() : Promise.resolve());
  analysis.runOf('genotype').values.min_count = '1';
  analysis.series.choose(['exact', 'genotype']);
  const ran = app.workflow.runSeries();
  await until(() => sorting.reached);
  app.workflow.stop();
  sorting.open();
  await ran;
  assert.equal(analysis.isDone('genotype'), false);
  assert.equal(analysis.series.outcome.kind, 'stopped');
  // Until the rows are sorted, which is done on the side, nothing is passed on.
  assert.equal(passedOn(analysis, 'exact'), null);
  await until(() => passedOn(analysis, 'exact') !== null);
  assert.equal(await onPage(app, passedOn(analysis, 'exact')), 'A: D2 D3 D4');
});

test('a file that was added under the plain name of a result is not taken for the result', async () => {
  const app = pageOn(new MemoryFolder());
  addPlate(app, 'A');
  await app.workflow.run('exact');
  const { analysis } = app.page;
  assert.equal(resultPath(analysis, 'exact'), RESULT);
  // Before, the plain name was looked for first, among all files.
  analysis.addFiles([new File(['well\tdonor\tsequence\n9\tX\tACGT\n'], 'known-alleles.tsv')], 'you');
  assert.equal(resultPath(analysis, 'exact'), RESULT);
  // The next step is given the result, and so is this one when it is run again and finds its result there.
  suggestInputs(analysis);
  assert.equal(analysis.runOf('genotype').values.input, RESULT);
  await app.workflow.run('exact');
  assert.equal(resultPath(analysis, 'exact'), RESULT);
  assert.equal(await onPage(app), 'A: D1 D2 D3 D4');
});

test('a file that was added under the very name of a result does not take its place', async () => {
  const app = pageOn(new MemoryFolder());
  addPlate(app, 'A');
  await app.workflow.run('exact');
  const { analysis } = app.page;
  // The same table of another plate, under the name both have.
  const stranger = new File(['well\tdonor\tsequence\n9\tX\tACGT\n'], RESULT);
  assert.deepEqual(analysis.addFiles([stranger], 'you'), ['known-alleles-added.tsv.gz']);
  assert.equal(await onPage(app), 'A: D1 D2 D3 D4');
  // Added after the result was taken away, it has the name, and is still no result of the step.
  analysis.files.remove(RESULT);
  assert.deepEqual(analysis.addFiles([stranger], 'you'), [RESULT]);
  assert.equal(resultPath(analysis, 'exact'), null);
});

test('a result that was there already is shown with the tables of the run that wrote it', async () => {
  const folder = new MemoryFolder();
  const app = pageOn(folder);
  addPlate(app, 'A');
  const { analysis } = app.page;
  const { values } = analysis.runOf('exact');
  await app.workflow.run('exact');
  // Another name for the plate, another setting; then the same once more, which computes nothing.
  namePlate(analysis, 'plate7');
  values.min_count = '2';
  await app.workflow.run('exact');
  const second = [...analysis.runOf('exact').produced].sort();
  assert.ok(second.length > 1 && second.every((path) => path.startsWith('plate7-')), second.join(' '));
  await app.workflow.run('exact');
  assert.deepEqual([...analysis.runOf('exact').produced].sort(), second);
  // So it is after the analysis was opened again, and for the first name.
  await app.keeping.keepNow();
  const later = pageOn(folder);
  await later.keeping.openAnalysis(analysis.id);
  const opened = later.page.analysis;
  namePlate(opened, '');
  opened.runOf('exact').values.min_count = '1';
  await later.workflow.run('exact');
  const first = opened.runOf('exact').produced;
  assert.ok(first.includes(RESULT) && first.length > 1 && first.every((path) => !path.startsWith('plate7-')), first.join(' '));
  assert.match(besidePath(opened, 'exact', 'spill-over.tsv'), /^known-alleles-spill-over/);
});

test('a name with a blank behind it is the name the program writes', async () => {
  const app = pageOn(new MemoryFolder());
  addPlate(app, 'A');
  const { analysis } = app.page;
  Object.assign(analysis.runOf('exact').values, { output: 'mine.tsv ', spill_output: './side.tsv' });
  await app.workflow.run('exact');
  assert.equal(resultPath(analysis, 'exact'), 'mine.tsv.gz');
  assert.match(writtenFor(analysis, 'exact', 'spill_output'), /^side\.tsv/);
  assert.equal(analysis.runOf('genotype').values.input, 'mine.tsv.gz');
});

test('a donor whose well no table names is given none', async () => {
  const app = pageOn(new MemoryFolder());
  const { analysis } = app.page;
  analysis.addFiles([new File(['donor\tgene\tallele_name\tcount\nZoe\tG1\tG1*01\t40\nAnna\tG1\tG1*01\t30\n'], 'mine.tsv')], 'you');
  analysis.runOf('genotype').values.input = 'mine.tsv';
  analysis.runOf('genotype').picked.add('input');
  await app.workflow.run('genotype');
  assert.equal(analysis.runOf('genotype').status, 'done');
  assert.deepEqual((await excludableOf(analysis, 'genotype')).donors.map(({ name, wells }) => [name, wells]), [['Anna', []], ['Zoe', []]]);
});

test('the tables beside a result kept by version 0.14.0 follow the name of the plate', async () => {
  const folder = new MemoryFolder();
  const app = pageOn(folder);
  addPlate(app, 'A');
  const { analysis } = app.page;
  namePlate(analysis, 'plate7');
  await app.workflow.run('exact');
  await app.keeping.keepNow();
  // As that version kept it: the name of the plate only before the result, and no word of the names beside it or of the runs.
  const { about, files } = await keptOf(folder, analysis.id);
  const { exact } = about.runs;
  exact.values.spill_output = 'known-alleles-spill-over.tsv';
  delete exact.auto.spill_output;
  delete exact.ran;
  exact.wrote = exact.values.output;
  await new Kept(folder).save('older', about, files.map(({ run, ...file }) => ({ ...file, copied: true })), []);
  const later = pageOn(folder);
  await later.keeping.listOthers();
  assert.equal(await later.keeping.openAnalysis('older'), true);
  const opened = later.page.analysis;
  assert.equal(resultPath(opened, 'exact'), 'plate7-known-alleles.tsv.gz');
  namePlate(opened, 'plate8');
  assert.deepEqual(['output', 'spill_output'].map((id) => opened.runOf('exact').values[id]), ['plate8-known-alleles.tsv', 'plate8-known-alleles-spill-over.tsv']);
});

test('what is shown of a result is read by what the run was given, not by what the form says now', async () => {
  const folder = new MemoryFolder();
  const app = pageOn(folder);
  addPlate(app, 'A');
  await app.workflow.run('exact');
  const { analysis } = app.page;
  const beside = writtenFor(analysis, 'exact', 'spill_output');
  assert.match(beside, /^known-alleles-spill-over\.tsv/);
  // The form is changed, and a file of the new name happens to be there.
  analysis.addFiles([new File(['x\n'], 'other.tsv')], 'you');
  Object.assign(analysis.runOf('exact').values, { spill_output: 'other.tsv', min_count: '77' });
  assert.equal(ranWith(analysis, 'exact').min_count, '1');
  assert.equal(writtenFor(analysis, 'exact', 'spill_output'), beside);
  // It is the same after the analysis was opened again.
  await app.keeping.keepNow();
  const later = pageOn(folder);
  assert.equal(await later.keeping.openAnalysis(analysis.id), true);
  assert.equal(ranWith(later.page.analysis, 'exact').min_count, '1');
  assert.equal(later.page.analysis.runOf('exact').values.min_count, '77');
  assert.equal(writtenFor(later.page.analysis, 'exact', 'spill_output'), beside);
});

test('a setting that was taken away stays away when the analysis is opened again', async () => {
  const folder = new MemoryFolder();
  const app = pageOn(folder);
  addPlate(app, 'A');
  const { analysis } = app.page;
  // The page asks for this table by itself; somebody does not want it.
  assert.equal(analysis.runOf('exact').values.spill_output, 'known-alleles-spill-over.tsv');
  analysis.runOf('exact').values.spill_output = undefined;
  await app.keeping.keepNow();
  const later = pageOn(folder);
  assert.equal(await later.keeping.openAnalysis(analysis.id), true);
  assert.equal(later.page.analysis.runOf('exact').values.spill_output, undefined);
});

test('the tables beside a result have the name of the plate too, unless they were named by hand', () => {
  const { page } = pageOn(new MemoryFolder());
  const { analysis } = page;
  analysis.runOf('haplotypes').values.pairs_output = 'my-pairs.tsv';
  namePlate(analysis, 'plate7');
  assert.equal(analysis.runOf('exact').values.output, 'plate7-known-alleles.tsv');
  assert.equal(analysis.runOf('exact').values.spill_output, 'plate7-known-alleles-spill-over.tsv');
  const { values } = analysis.runOf('haplotypes');
  assert.deepEqual([values.blocks_output, values.donors_output, values.pairs_output], ['plate7-haplotypes-blocks.tsv', 'plate7-haplotypes-of-donors.tsv', 'my-pairs.tsv']);
});
