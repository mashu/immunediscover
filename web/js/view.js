// The page as a whole: every part drawn, the step or file that is shown,
// and the note on threads in the header.
//
// `viewOf(app)` gives the parts of the page (`app` in main.js) one
// object to draw with, `app.view`: each of its functions draws one part
// of the page from the state as it is.

import { drawAnalysis, drawLoading } from './analysisview.js';
import { drawPlate, drawStep } from './benchview.js';
import { byId } from './dom.js';
import { ONE_THREAD } from './engine.js';
import { drawFiles, drawPlateName, drawRunTicked, drawSteps } from './railview.js';
import { drawExcluded, drawMessages, drawResults } from './resultsview.js';
import { COMMANDS, SUMMED_UP, isStep } from './state.js';
import { showWritten } from './steps.js';

/** What the note on threads in the header says, from what the engine says of them (engine.js `threadState`). */
export function threadsNote({ threads, why }) {
  return threads > 1
    ? { title: `${threads} threads`, text: `Long work (aligning reads, looking for flanks, merging pairs) is spread over the ${threads} cores of this computer. Reading and writing tables is done by one. The messages of a step say on how many threads it worked.` }
    : { title: 'Long steps run on one core', text: ONE_THREAD[why] };
}

/** On how many threads long steps run, and why not on more: the note in the header. */
async function drawThreads(app) {
  const said = await app.engine.threadState();
  const note = byId('threads');
  note.textContent = said.threads > 1 ? `${said.threads} threads` : '1 thread';
  note.classList.toggle('held-back', said.threads === 1);
  app.view.threadsNote = threadsNote(said);
}

function drawAll(app) {
  drawLoading(app);
  drawAnalysis(app);
  drawSteps(app);
  drawFiles(app);
  drawStep(app);
  drawPlate(app);
  drawResults(app);
  app.keeping.keepSoon();
}

/** Put the step or command `key` on the page, on the tab that suits how its last run ended. */
function show(app, key) {
  const { analysis } = app.page;
  analysis.current = key;
  analysis.chose = true;
  analysis.find = { donors: '', alleles: '' };
  const state = key === COMMANDS ? null : analysis.runOf(key);
  analysis.tab = state?.status === 'done' ? (isStep(key) && SUMMED_UP.has(key) ? 'summary' : 'tables') : 'messages';
  showWritten(analysis);
  drawAll(app);
  byId('work').focus({ preventScroll: true });
}

function showFile(app, path) {
  Object.assign(app.page.analysis, { shownFile: path, tab: 'tables' });
  drawResults(app).then(() => byId('results').scrollIntoView({ behavior: 'smooth', block: 'start' }));
}

/** The functions that draw the page, each one part of it, for the parts of the page (`app`). */
export function viewOf(app) {
  return {
    all: () => drawAll(app),
    loading: () => drawLoading(app),
    analysis: () => drawAnalysis(app),
    steps: () => drawSteps(app),
    files: () => drawFiles(app),
    plateName: () => drawPlateName(app),
    runTicked: () => drawRunTicked(app),
    step: () => drawStep(app),
    plate: () => drawPlate(app),
    results: () => drawResults(app),
    excluded: () => drawExcluded(app),
    messages: (state) => drawMessages(state),
    threads: () => drawThreads(app),
    show: (key) => show(app, key),
    showFile: (path) => showFile(app, path),
    /** what the note on threads says when the pointer is on it: `{ title, text }` */
    threadsNote: null,
  };
}
