// Running the steps: one step or command, the ticked steps one after
// the other, and the rows sorted by what is excluded.

import { drawPlate, drawStep } from './benchview.js';
import { commandFor, isNothing, tablesFor, withName, withNames } from './excluded.js';
import { keepSoon } from './keeping.js';
import { Screen } from './log.js';
import { STEPS, stepById } from './pipeline.js';
import { drawFiles, drawSteps } from './railview.js';
import { regionsRead } from './regions.js';
import { drawExcluded, drawMessages, drawResults } from './resultsview.js';
import { LOG_FILE, changesOf, errorSaid, producedBy, shownFirst, writtenAs } from './runs.js';
import { orderOf, takenFrom } from './series.js';
import { commandLine } from './spec.js';
import { METRIC_OF_STEP, SUMMED_UP, app, commandOf, isStep, stateOf } from './state.js';
import { percentOf, readNow, rebuildPlate, resultPath, suggestInputs, tooFewOf } from './steps.js';
import { readTable, rowsIn } from './tables.js';
import { drawAll, drawThreads } from './view.js';

export const sleep = (milliseconds) => new Promise((resolve) => setTimeout(resolve, milliseconds));

/** Ask the program something on the side, as soon as it is free. */
export async function quietly(args, files, onText = () => {}) {
  for (;;) {
    while (app.engine.running) await sleep(40);
    try {
      return await app.engine.run(args, files, onText, { quick: true });
    } catch (error) {
      // Another question got in first.
      if (!/already running/.test(error.message)) throw error;
    }
  }
}

/**
 * Have the program sort the rows of a step's result: those that are
 * passed on, and those of the donors and alleles excluded there. Does
 * nothing when they are sorted already; resolves to whether files changed.
 */
export async function sortExcludedOf(key) {
  const state = app.runs.get(key);
  const result = state ? resultPath(key) : null;
  if (!result) return false;
  const choice = state.excluded;
  const before = state.sorted?.files ?? [];
  if (isNothing(choice)) {
    if (!state.sorted) return false;
    for (const path of before) app.files.all.delete(path);
    state.sorted = null;
    return true;
  }
  const stamp = JSON.stringify([result, app.files.all.get(result).added, choice.donors, choice.alleles]);
  if (state.sorted?.stamp === stamp && (state.sorted.error || app.files.has(tablesFor(result).includedFile))) return false;
  app.excluding = key;
  if (app.current === key && app.tab === 'excluded') drawResults();
  const screen = new Screen();
  let done;
  try {
    done = await quietly(commandFor(result, choice), new Map([[result, app.files.blob(result)]]), (text) => screen.write(text));
  } catch (error) {
    done = { code: null, crash: error.message, files: [] };
  }
  app.excluding = null;
  for (const path of before) app.files.all.delete(path);
  if (done.code === 0) {
    // The run was given the result alone and no log: what it wrote are the two tables and what belongs to them.
    const written = changesOf(done).written.filter((file) => file.path !== LOG_FILE);
    for (const file of written) app.files.all.set(file.path, { blob: file.blob, from: key, added: ++app.files.count });
    // How many rows went where is counted in the tables themselves.
    const { includedFile, excludedFile } = tablesFor(result);
    const rowsOf = async (path) => (app.files.has(path) ? rowsIn(app.files.blob(path)) : 0);
    const [out, included] = [await rowsOf(excludedFile), await rowsOf(includedFile)];
    state.sorted = { stamp, files: written.map((file) => file.path), out, included, rows: out + included };
  } else {
    const lines = screen.plain().split('\n').filter(Boolean);
    state.sorted = { stamp, files: [], error: errorSaid(screen.plain())?.split('\n')[0] ?? done.crash ?? lines.at(-1) ?? 'The rows could not be sorted.' };
  }
  return true;
}

export let sorting = Promise.resolve(false);

/** Sort the rows of every step by what is excluded there, one step after the other. Resolves to whether files changed. */
export function sortExcluded() {
  sorting = sorting.then(async () => {
    let changed = false;
    for (const step of STEPS) changed = (await sortExcludedOf(step.id)) || changed;
    return changed;
  });
  return sorting;
}

export let sortTimer = null;

/** After a change of what is excluded: show it at once, and have the rows sorted shortly. */
export function excludedChanged() {
  drawSteps();
  drawPlate();
  drawExcluded();
  keepSoon();
  clearTimeout(sortTimer);
  sortTimer = setTimeout(async () => {
    // A step that is running sorts them when it has finished.
    if (app.running) return;
    const changed = await sortExcluded();
    suggestInputs();
    drawSteps();
    if (changed) {
      drawFiles();
      drawStep();
    }
    drawExcluded();
    keepSoon();
  }, 450);
}

/** Exclude a donor or an allele from what a step passes on (`out`), or bring it back. */
export function exclude(key, kind, name, out) {
  const state = stateOf(key);
  state.excluded = withName(state.excluded, kind, name, out);
  excludedChanged();
}

/** Exclude several donors or alleles at once, or bring them all back. */
export function excludeAll(key, kind, names, out) {
  const state = stateOf(key);
  state.excluded = withNames(state.excluded, kind, names, out);
  excludedChanged();
}

// ---------------------------------------------------------------- running

export function errorOf(state, result) {
  if (result.crash === 'stopped') return null;
  // The message of the program, where it wrote one.
  const said = errorSaid(state.screen.plain());
  if (said !== null) return said;
  if (result.crash) return `The program stopped unexpectedly (${result.crash}). The messages below show how far it came.`;
  return state.screen.plain().split('\n').filter(Boolean).slice(-3).join('\n');
}

export async function run(key) {
  if (app.running || app.starting) return;
  const state = stateOf(key);
  if (isStep(key)) {
    // What is excluded at the steps before is sorted out first: the step
    // reads their tables without it.
    app.starting = true;
    clearTimeout(sortTimer);
    await sortExcluded();
    app.starting = false;
    suggestInputs();
  }
  const { args, missing } = commandLine(commandOf(key), state.values);
  if (missing.length > 0) return;
  if (isStep(key)) state.read = readNow(key);
  const writes = isStep(key) ? state.values[Object.keys(stepById(key).results)[0]] : null;
  const took = state.status === 'done' ? state.seconds : null;
  Object.assign(state, { status: 'running', screen: new Screen(), said: '', error: null, produced: [], seconds: null, oneThread: null, tooFew: null });
  app.running = key;
  app.tab = 'messages';
  drawAll();

  let due = false;
  const result = await app.engine.run(args, app.files.blobs(), (text) => {
    state.screen.write(text);
    state.said += text;
    if (due) return;
    due = true;
    requestAnimationFrame(() => {
      due = false;
      if (app.current === key && app.tab === 'messages') drawMessages(state);
    });
  });

  app.running = null;
  state.seconds = result.seconds;
  // A long run that had to do with one thread says so, with the reason.
  state.oneThread = result.threads === 1 && result.why && result.seconds >= 5 ? result.why : null;
  drawThreads();
  // What the run leaves: all it wrote when it succeeded, its lines in the log otherwise.
  const changes = changesOf(result);
  for (const path of changes.removed) app.files.all.delete(path);
  // A file of the analysis that the page did not hold and that the run removed is no longer part of it.
  if (app.analysis) app.analysis.missing = app.analysis.missing.filter((file) => !changes.removed.includes(file.path));
  for (const file of changes.written) app.files.all.set(file.path, { blob: file.blob, from: file.path === LOG_FILE ? 'log' : key, added: ++app.files.count });
  if (result.code === 0) {
    state.status = 'done';
    state.wrote = writes;
    const listed = new Set(app.files.visible().map((file) => file.path));
    const shown = (path) => path !== LOG_FILE && listed.has(path);
    // A step whose result was already there computes nothing: what it
    // wrote before is still what it wrote.
    const { computed, produced } = producedBy({
      wrote: changes.written.map((file) => file.path).filter(shown),
      result: writtenAs(writes, shown),
      own: app.files.visible().filter((file) => file.from === key && shown(file.path) && !(state.sorted?.files ?? []).includes(file.path)).sort((a, b) => a.added - b.added).map((file) => file.path),
    });
    state.produced = produced;
    // The time of the run that computed the result stays with the step.
    if (!computed && took !== null) state.seconds = took;
    app.shownFile = shownFirst(produced, isStep(key) ? resultPath(key) : null);
    const summarised = isStep(key) && SUMMED_UP.has(key);
    app.tab = summarised ? 'summary' : state.produced.length > 0 ? 'tables' : 'messages';
    if (key in METRIC_OF_STEP) Object.assign(app.plate, { metric: METRIC_OF_STEP[key], animate: true });
    state.tooFew = await tooFewOf(key);
  } else {
    state.tooFew = null;
    state.status = result.crash === 'stopped' ? 'idle' : 'failed';
    state.error = errorOf(state, result);
    app.tab = 'messages';
  }
  // The new result is sorted by what is excluded at this step.
  if (isStep(key)) await sortExcluded();
  suggestInputs();
  await rebuildPlate();
  drawAll();
  app.plate.animate = false;
}

/** Run the ticked steps one after the other; stop at the first that does not end well. */
export async function runSeries() {
  if (app.running || app.series.running) return;
  const series = app.series;
  Object.assign(series, { running: true, order: orderOf(STEPS, series.chosen).map((step) => step.id), at: 0, outcome: null });
  // What an earlier ticked step writes is taken from that step, whatever
  // was chosen for it by hand before.
  const before = new Set();
  for (const key of series.order) {
    const step = stepById(key);
    for (const argument of commandOf(key).arguments) if (takenFrom(step, argument, before)) stateOf(key).picked.delete(argument.id);
    before.add(key);
  }
  let outcome = null;
  // The page shows the step that runs, as long as the reader stays with the run.
  let shown = null;
  for (const [at, key] of series.order.entries()) {
    series.at = at;
    // The step takes what the steps before it have just written.
    suggestInputs();
    if (commandLine(commandOf(key), stateOf(key).values).missing.length > 0) {
      outcome = { kind: 'lacking', step: key };
      if (app.current === shown) app.current = key;
      break;
    }
    if (shown === null || app.current === shown) app.current = key;
    shown = key;
    await run(key);
    const { status, tooFew } = stateOf(key);
    if (status !== 'done') {
      outcome = { kind: status === 'failed' ? 'failed' : 'stopped', step: key };
      break;
    }
    // A step that let too few reads through stops the row: the next steps would work on a remnant.
    if (tooFew) {
      outcome = { kind: 'few', step: key, said: `only ${percentOf(tooFew.share)} ${tooFew.what}` };
      break;
    }
  }
  Object.assign(series, { running: false, outcome: outcome ?? { kind: 'done' } });
  drawAll();
}

/** Kept per FASTA file: the regions of its alleles, as the program wrote them. */
export const regionsOfFile = new WeakMap();

/**
 * The framework and complementarity-determining regions of the alleles of
 * a FASTA file, from the table `fasta regions` writes for it. `null` when
 * the file is not there or the program is busy with a step.
 */
export async function regionsOfAlleles(path) {
  const file = path && app.files.all.get(path);
  if (!file) return null;
  if (regionsOfFile.has(file.blob)) return regionsOfFile.get(file.blob);
  if (app.running) return null;
  try {
    const result = await quietly(['fasta', 'regions', path, 'regions.tsv', '--no-log'], new Map([[path, file.blob]]));
    const written = result.code === 0 ? result.files.find((entry) => entry.path === 'regions.tsv') : null;
    if (!written) return null;
    const read = regionsRead(await readTable(written.blob));
    regionsOfFile.set(file.blob, read);
    return read;
  } catch {
    return null;
  }
}

/** Ask the program what its steps use when a field is left empty. */
export async function learnUsualValues() {
  for (const step of STEPS.filter((s) => s.usualValues)) {
    let text = '';
    const result = await app.engine.run(step.usualValues.command, new Map(), (piece) => { text += piece; }, { quick: true });
    if (result.code !== 0) continue;
    // A table: "option  default  -g V  -g D  -g J", then a row per option.
    const lines = text.split('\n').map((line) => line.trim());
    const head = lines.findIndex((line) => /^option\s/.test(line));
    if (head < 0) continue;
    const columns = lines[head].split(/\s{2,}/).slice(1);
    const rows = new Map();
    for (const line of lines.slice(head + 1)) {
      if (!line.startsWith('--')) break;
      const cells = line.split(/\s+/);
      rows.set(cells[0].slice(2), Object.fromEntries(columns.map((name, i) => [name, cells[i + 1]])));
    }
    app.usual.set(step.id, rows);
  }
}
