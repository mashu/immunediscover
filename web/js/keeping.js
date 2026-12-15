// The analyses kept between visits: keeping the one on the page, opening
// another, beginning a new one and deleting one.

import { drawAnalysis } from './analysisview.js';
import { FROM_DATABASE, FROM_GENOMES } from './database.js';
import { nothing } from './excluded.js';
import { ChangedElsewhere, filesToKeep, isCopied, isSent, newId, ofAnalysis, rememberAnalysis } from './kept.js';
import { Screen } from './log.js';
import { STEPS } from './pipeline.js';
import { PlateModel } from './platemodel.js';
import { drawPlateName } from './railview.js';
import { shownFirst } from './runs.js';
import { lastDone } from './series.js';
import { COMMANDS, METRIC_OF_STEP, SUMMED_UP, app, isDone, isStep, stateOf } from './state.js';
import { rebuildPlate, resultPath, suggestInputs } from './steps.js';
import { drawAll } from './view.js';

// ------------------------------------------------- analyses that are kept

/** The files of the page that are its own: they come with it and belong to no analysis. */
export const OWN_OF_PAGE = [FROM_DATABASE, FROM_GENOMES];
/** Where files come from that somebody added: these are not copied when they are large. */
export const ADDED_BY_HAND = ['you', 'example'];

/**
 * What of the page makes an analysis: its files, and what was set and
 * run. The work files of the program are not kept (kept.js).
 */
export function analysisNow() {
  const files = filesToKeep([...app.files.all].map(([path, file]) => ({ path, blob: file.blob, from: file.from, added: file.added })), {
    own: OWN_OF_PAGE,
    // A folder of the server takes every file up to a size; the browser everything the steps wrote, and of what was added the smaller files.
    copied: (file) => (app.keptIn ? isSent(file) : isCopied(file, ADDED_BY_HAND)),
  });
  const runs = {};
  for (const [key, state] of app.runs) {
    runs[key] = {
      values: state.values, picked: [...state.picked], auto: state.auto,
      status: state.status === 'running' ? 'idle' : state.status,
      seconds: state.seconds, error: state.error, wrote: state.wrote, produced: state.produced, said: state.said ?? '',
      excluded: state.excluded, sorted: state.sorted, read: state.read, tooFew: state.tooFew ?? null,
    };
  }
  const about = {
    name: app.name,
    created: app.analysis?.created ?? Date.now(),
    steps: STEPS.filter((step) => app.runs.get(step.id)?.status === 'done').map((step) => step.id),
    runs, ticked: [...app.series.chosen], current: app.current, tab: app.tab,
  };
  return { about, files };
}

export let keepTimer = null;

/** Keep the analysis shortly: after the last of several changes, not after each. */
export function keepSoon() {
  if (!app.kept || app.opening || app.running) return;
  clearTimeout(keepTimer);
  keepTimer = setTimeout(keepNow, 400);
}

/**
 * Write the analysis of the page where analyses are kept. An empty page
 * is none. What the page does not hold of it stays part of it.
 */
export async function keepNow() {
  clearTimeout(keepTimer);
  if (!app.kept || app.opening) return;
  const { about, files } = analysisNow();
  if (!app.analysis && files.length === 0) return;
  if (!app.analysis) app.analysis = { id: newId(), created: about.created, missing: [] };
  const id = app.analysis.id;
  app.analysis.missing = app.analysis.missing.filter((file) => !app.files.has(file.path));
  app.keeping = true;
  drawAnalysis();
  try {
    await app.kept.save(id, about, files, app.analysis.missing);
    Object.assign(app, { notKept: null, changedElsewhere: null });
    rememberAnalysis(id);
  } catch (error) {
    console.warn('The analysis could not be kept:', error);
    app.notKept = error?.message || 'it could not be written';
    app.changedElsewhere = error instanceof ChangedElsewhere ? (error.deleted ? 'deleted' : 'changed') : null;
  }
  app.keeping = false;
  drawAnalysis();
}

/**
 * Keep what is on the page as a new analysis, beside the one that was
 * changed elsewhere. Of the files the page does not hold, those that
 * were never copied stay named.
 */
export async function keepAsNew() {
  if (!app.kept || app.running || !app.analysis) return;
  app.analysis = { id: newId(), created: Date.now(), missing: app.analysis.missing.filter((file) => !file.copied) };
  Object.assign(app, { notKept: null, changedElsewhere: null });
  await keepNow();
  await listOthers();
  drawAnalysis();
}

/** Take everything of an analysis off the page: what the page brings stays. */
export function clearAnalysis() {
  app.runs.clear();
  for (const [path, file] of [...app.files.all]) if (ofAnalysis(file, OWN_OF_PAGE)) app.files.all.delete(path);
  app.tables.clear();
  app.model = new PlateModel();
  Object.assign(app, { name: '', current: STEPS[0].id, chose: false, tab: 'summary', shownFile: null, analysis: null, notKept: null, changedElsewhere: null });
  app.series = { chosen: new Set(), running: false, order: [], at: 0, outcome: null };
  Object.assign(app.plate, { metric: null, plate: 0, selected: null, log: false });
}

/** The other analyses that are kept, the one worked on last first. */
export async function listOthers() {
  app.unopened = null;
  try {
    app.others = app.kept ? (await app.kept.list()).filter((entry) => entry.id !== app.analysis?.id) : [];
  } catch (error) {
    app.others = [];
    app.unopened = `The kept analyses could not be listed: ${error?.message || error}.`;
  }
}

/** Begin a new analysis: the one on the page is kept first. */
export async function newAnalysis() {
  if (app.running) return;
  await keepNow();
  clearAnalysis();
  rememberAnalysis(null);
  await listOthers();
  suggestInputs();
  await rebuildPlate();
  drawPlateName();
  drawAll();
}

/** Put an analysis that was kept back on the page; the one on the page is kept first. */
export async function openAnalysis(id) {
  if (app.running) return false;
  await keepNow();
  let found = null;
  try {
    found = await app.kept.open(id);
  } catch (error) {
    app.unopened = `The analysis could not be opened: ${error?.message || error}.`;
    drawAnalysis();
    return false;
  }
  if (!found) return false;
  app.opening = true;
  clearAnalysis();
  const { about } = found;
  app.analysis = { id, created: about.created, missing: found.missing };
  app.unopened = null;
  rememberAnalysis(id);
  for (const file of found.files) app.files.all.set(file.path, { blob: file.blob, from: file.from, added: file.added });
  app.files.count = Math.max(app.files.count, ...found.files.map((file) => file.added));
  app.name = about.name ?? '';
  for (const [key, was] of Object.entries(about.runs ?? {})) {
    let state = null;
    try {
      state = stateOf(key);
    } catch {
      // A step or command this version of the page does not have.
      continue;
    }
    Object.assign(state.values, was.values);
    Object.assign(state, {
      picked: new Set(was.picked ?? []), auto: was.auto ?? state.auto,
      status: was.status ?? 'idle', seconds: was.seconds ?? null, error: was.error ?? null, wrote: was.wrote ?? null,
      produced: (was.produced ?? []).filter((path) => app.files.has(path)), said: was.said ?? '',
      excluded: { ...nothing(), ...was.excluded }, sorted: was.sorted ?? null, read: was.read ?? null, tooFew: was.tooFew ?? null,
    });
    if (state.said) {
      state.screen = new Screen();
      state.screen.write(state.said);
    }
  }
  app.series.chosen = new Set((about.ticked ?? []).filter((step) => STEPS.some((known) => known.id === step)));
  // An analysis opens on the last step that ran to its end; one in
  // which none has, on what was on the page when it was kept.
  const known = (key) => key === COMMANDS || app.runs.has(key) || STEPS.some((step) => step.id === key);
  const last = lastDone(STEPS, isDone);
  if (last) {
    app.current = last;
    app.chose = true;
    app.tab = SUMMED_UP.has(last) ? 'summary' : 'tables';
  } else {
    if (known(about.current)) app.current = about.current;
    app.tab = about.tab ?? 'summary';
  }
  const state = app.current === COMMANDS ? null : stateOf(app.current);
  if (state?.produced.length) app.shownFile = shownFirst(state.produced, isStep(app.current) ? resultPath(app.current) : null);
  if (state?.status === 'done' && METRIC_OF_STEP[app.current]) app.plate.metric = METRIC_OF_STEP[app.current];
  app.opening = false;
  await listOthers();
  suggestInputs();
  await rebuildPlate();
  drawPlateName();
  drawAll();
  return true;
}

/** Remove the analysis on the page from the storage and from the page. */
export async function deleteAnalysis() {
  if (app.running || !app.analysis) return;
  clearTimeout(keepTimer);
  const { id } = app.analysis;
  app.opening = true;
  clearAnalysis();
  rememberAnalysis(null);
  try {
    await app.kept.remove(id);
    app.notKept = null;
  } catch (error) {
    app.notKept = error?.message || 'it could not be removed';
  }
  app.opening = false;
  await listOthers();
  suggestInputs();
  await rebuildPlate();
  drawPlateName();
  drawAll();
}
