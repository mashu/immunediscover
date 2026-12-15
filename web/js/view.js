// The page as a whole: every part drawn, the step or file that is shown,
// and the note on threads in the header.

import { drawAnalysis } from './analysisview.js';
import { drawPlate, drawStep } from './benchview.js';
import { byId } from './dom.js';
import { ONE_THREAD } from './engine.js';
import { keepSoon } from './keeping.js';
import { drawFiles, drawSteps } from './railview.js';
import { drawResults } from './resultsview.js';
import { shownFirst } from './runs.js';
import { COMMANDS, METRIC_OF_STEP, SUMMED_UP, app, isStep, stateOf } from './state.js';
import { resultPath } from './steps.js';

/** On how many threads long steps run, and why not on more: the note in the header. */
export async function drawThreads() {
  const { threads, why } = await app.engine.threadState();
  const note = byId('threads');
  note.textContent = threads > 1 ? `${threads} threads` : '1 thread';
  note.classList.toggle('held-back', threads === 1);
  app.threads = threads > 1
    ? { title: `${threads} threads`, text: `Long work (aligning reads, looking for flanks, merging pairs) is spread over the ${threads} cores of this computer. Reading and writing tables is done by one. The messages of a step say on how many threads it worked.` }
    : { title: 'Long steps run on one core', text: ONE_THREAD[why] };
}

export function drawAll() {
  drawAnalysis();
  drawSteps();
  drawFiles();
  drawStep();
  drawPlate();
  drawResults();
  keepSoon();
}

export function show(key) {
  app.current = key;
  app.chose = true;
  app.find = { donors: '', alleles: '' };
  const state = key === COMMANDS ? null : stateOf(key);
  app.tab = state?.status === 'done' ? (isStep(key) && SUMMED_UP.has(key) ? 'summary' : 'tables') : 'messages';
  if (state?.produced.length) app.shownFile = shownFirst(state.produced, isStep(app.current) ? resultPath(app.current) : null);
  if (state?.status === 'done' && METRIC_OF_STEP[key]) app.plate.metric = METRIC_OF_STEP[key];
  drawAll();
  byId('work').focus({ preventScroll: true });
}

export function showFile(path) {
  app.shownFile = path;
  app.tab = 'tables';
  drawResults().then(() => byId('results').scrollIntoView({ behavior: 'smooth', block: 'start' }));
}
