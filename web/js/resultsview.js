// The results below the bench: the files a run wrote, a summary, the
// tables, what is excluded and the messages of the program. Every
// function takes the parts of the page (`app` in main.js).

import { byId, fill, h, rich } from './dom.js';
import { ONE_THREAD } from './engine.js';
import { countOf, tablesFor } from './excluded.js';
import { excludedView } from './excludedview.js';
import { explained } from './explain.js';
import { knownAlleles } from './fasta.js';
import { download } from './files.js';
import { stepById } from './pipeline.js';
import { commandOfRun } from './railview.js';
import { messages, preview, summaryOf } from './results.js';
import { COMMANDS, SUMMED_UP, isStep } from './state.js';
import { besidePath, excludableOf, lateSteps, ranWith, resultPath, table, written, writtenFor } from './steps.js';
import { TableRefused, percentOf, sizeOf } from './tables.js';
import { zipOf } from './zip.js';

/** What each tab of the results holds. */
const TAB_MEANING = {
  summary: 'Figures and charts made from the tables this run wrote.',
  tables: 'The files this run wrote, to look at and to download.',
  excluded: 'Donors and alleles left out of the steps that follow this one.',
  messages: 'What the program said while it ran, as a terminal would show it: counts, warnings and how long each stretch took.',
};

/**
 * The tabs of the results of a run, in order: a summary of a step that
 * sums up what it ran to the end, the tables when it wrote any or one is
 * shown, what is excluded when there is something to choose from
 * (`excludable`), and the messages.
 */
export function tabsOf(analysis, key, state, excludable) {
  return [
    isStep(key) && SUMMED_UP.has(key) && state.status === 'done' ? 'summary' : null,
    written(analysis, key).length > 0 || (analysis.shownFile && analysis.tab === 'tables') ? 'tables' : null,
    excludable ? 'excluded' : null,
    'messages',
  ].filter(Boolean);
}

/** What a tab is called; the tab "Excluded" says how many are excluded at the step. */
function tabLabel(id, state) {
  if (id !== 'excluded') return { summary: 'Summary', tables: 'Tables', messages: 'Messages' }[id];
  const out = countOf(state.excluded);
  return ['Excluded', h('span', { class: 'tab-count', id: 'excluded-count', hidden: out === 0 }, out > 0 ? String(out) : '')];
}

/**
 * Draw what the results show of what is excluded: the count on the tab
 * and, when it is open, the tab itself. A summary stays as it is: its
 * ticks are set, and what was opened in it stays open.
 */
export function drawExcluded(app) {
  const { view } = app;
  const { analysis } = app.page;
  const count = byId('excluded-count');
  if (count) {
    const out = countOf(analysis.runs.get(analysis.current)?.excluded);
    count.textContent = out > 0 ? String(out) : '';
    count.hidden = out === 0;
  }
  if (analysis.tab !== 'excluded') return;
  // The tick that was used keeps the focus, for whoever goes through the list with the keyboard.
  const focused = document.activeElement?.closest?.('.tick, .well-tick');
  const [name, kind] = [focused?.dataset.name, focused?.className.split(' ')[0]];
  view.results().then(() => {
    if (name) [...byId('results').querySelectorAll(`.${kind}`)].find((tick) => tick.dataset.name === name)?.querySelector('input').focus({ preventScroll: true });
  });
}

/** The tab "Excluded" of the step `key` of `analysis`. */
function excludedPanel(app, analysis, key, state, list) {
  const { view, workflow } = app;
  const result = resultPath(analysis, key);
  const { includedFile, excludedFile } = tablesFor(result);
  const what = { [includedFile]: 'what the steps after this one read', [excludedFile]: 'the rows of what is excluded' };
  return excludedView({
    step: stepById(key), choice: state.excluded, list,
    written: state.sorted, writing: state.sorting,
    files: Object.keys(what).filter((path) => analysis.files.has(path)).map((path) => ({ path, blob: analysis.files.blob(path), what: what[path] })),
    late: lateSteps(analysis).map((id) => stepById(id)),
    find: analysis.find,
    toggle: (kind, name, out) => workflow.exclude(key, kind, name, out),
    toggleAll: (kind, names, out) => workflow.excludeAll(key, kind, names, out),
    bringBack: () => workflow.bringBack(key),
    runLate: () => workflow.runLate(),
    sortAgain: () => workflow.sortAgain(key),
    download,
    icon: downloadIcon,
    setFind: (kind, text) => {
      analysis.find[kind] = text;
      view.results().then(() => {
        const box = byId('results').querySelector(`.tick-find[data-find="${kind}"]`);
        box?.focus({ preventScroll: true });
        box?.setSelectionRange(text.length, text.length);
      });
    },
  });
}

export const downloadIcon = () => h('svg', { viewBox: '0 0 16 16', 'aria-hidden': 'true' }, h('path', { d: 'M8 1.5v8.2m0 0L4.6 6.4M8 9.7l3.4-3.3M2.5 12.5V14h11v-1.5' }));

/**
 * Download several files in one go: as a .zip, or one after the other
 * when they are too large for one.
 */
export async function downloadAll(name, files, button) {
  const words = button.textContent;
  button.disabled = true;
  button.textContent = 'Packing';
  try {
    const zip = await zipOf(files.map((file) => ({ name: file.path, blob: file.blob })));
    if (zip) download(`${name}.zip`, zip);
    else for (const file of files) download(file.path, file.blob);
  } finally {
    button.disabled = false;
    button.textContent = words;
  }
}

/** The files the last run of a step wrote, each with its download, above the tabs. */
function producedBar(analysis, key, state) {
  // The result first, then what was written beside it.
  const main = isStep(key) ? resultPath(analysis, key) : null;
  const files = written(analysis, key).sort((a, b) => Number(b === main) - Number(a === main))
    .map((path) => ({ path, blob: analysis.files.blob(path) }));
  if (files.length === 0) return null;
  return h('div', { class: 'produced' },
    explained(h('span', { class: 'produced-title' }, files.length === 1 ? 'Written by this run' : `Written by this run: ${files.length} files`), 'The files the last run of this step wrote. They are also listed under Files, on the left.'),
    h('ul', {}, files.map((file) => h('li', {},
      h('button', { type: 'button', class: 'download', title: `Download ${file.path}`, onclick: () => download(file.path, file.blob) },
        downloadIcon(), h('span', {}, file.path), h('small', {}, sizeOf(file.blob.size)))))),
    files.length > 1 ? h('button', { type: 'button', class: 'quiet', onclick: (event) => downloadAll(`immunediscover-${commandOfRun(key).replace(/ /g, '-')}`, files, event.currentTarget) }, 'All as .zip') : null);
}

/** What the program said in a run, in the open tab; it stays at its end while the run goes on, unless the reader scrolled up. */
export function drawMessages(state) {
  const host = byId('tab-body');
  if (!host) return;
  const old = host.querySelector('.messages');
  const atEnd = !old || old.scrollTop + old.clientHeight >= old.scrollHeight - 24;
  const drawn = messages(state.screen);
  fill(host, drawn);
  if (atEnd) drawn.scrollTop = drawn.scrollHeight;
}

/** The summary of the result of the step `key` of `analysis`. */
function summary(app, analysis, key, state, excludable) {
  const { workflow } = app;
  return summaryOf(key, {
    model: analysis.model,
    resultPath: (stepId) => resultPath(analysis, stepId),
    table: (path) => table(analysis, path),
    // A table the step wrote beside its result; one it did not write is empty.
    beside: (ending) => table(analysis, besidePath(analysis, key, ending)),
    writtenFor: (id) => writtenFor(analysis, key, id),
    // What the run that made the result was set to: the form may say something else by now.
    values: ranWith(analysis, key),
    setting: (long) => {
      const option = analysis.commandOf(key).arguments.find((argument) => argument.long === long);
      return option ? ranWith(analysis, key)[option.id] ?? option.default.join(' ') : undefined;
    },
    // Run the step again with some of its options set anew: `{ long: value }`.
    again: (options) => {
      for (const [long, value] of Object.entries(options)) {
        const id = analysis.commandOf(key).arguments.find((argument) => argument.long === long)?.id;
        if (id) analysis.runOf(key).values[id] = value;
      }
      workflow.run(key);
    },
    // The known alleles the step was run with, to lay new sequences beside (`knownAlleles`).
    database: async () => {
      const path = ranWith(analysis, key).fasta;
      const file = path && analysis.files.all.get(path);
      return file ? knownAlleles(path, file.blob) : { alleles: null, why: null };
    },
    // The regions of those alleles, to mark them where a sequence differs.
    regions: () => workflow.regionsOfAlleles(ranWith(analysis, key).fasta),
    // The ticks that exclude an allele from what the step passes on.
    exclusion: excludable ? { isOut: (kind, name) => state.excluded[kind].includes(name), toggle: (kind, name, isOut) => workflow.exclude(key, kind, name, isOut), setAll: (kind, names, isOut) => workflow.excludeAll(key, kind, names, isOut) } : null,
  });
}

export async function drawResults(app) {
  const { page, view } = app;
  const { analysis } = page;
  const host = byId('results');
  const key = analysis.current;
  if (key === COMMANDS) {
    fill(host);
    return;
  }
  // While a table was read, something else may have come on the page.
  const isShown = () => page.analysis === analysis && analysis.current === key;
  const state = analysis.runOf(key);
  if (!state.screen) {
    const shown = analysis.shownFile && analysis.tab === 'tables' ? await fileView(app, analysis) : h('p', { class: 'empty' }, 'Results appear here when the step has run: a summary, the tables it wrote and the messages of the program.');
    if (isShown()) fill(host, shown);
    return;
  }
  const excludable = isStep(key) ? await excludableOf(analysis, key) : null;
  if (!isShown()) return;
  const tabs = tabsOf(analysis, key, state, excludable);
  if (!tabs.includes(analysis.tab)) analysis.tab = tabs[0];
  const body = h('div', { id: 'tab-body', class: 'tab-body', role: 'tabpanel' });
  fill(host,
    state.status === 'failed' ? h('div', { class: 'banner error', role: 'alert' }, h('strong', {}, 'The step stopped with an error'), h('pre', {}, state.error)) : null,
    state.status === 'done' && state.tooFew ? h('div', { class: 'banner error', role: 'alert' },
      h('strong', {}, `The step failed: only ${percentOf(state.tooFew.share)} ${state.tooFew.what}`),
      h('p', {}, 'A step that lets fewer than half through counts as failed, and the steps ticked after it are not run. Its result is there to look at: the summary and the messages say where the rest went. Change the settings and run the step again, or go on with what there is by running the next step yourself.')) : null,
    state.oneThread ? h('div', { class: 'banner note' }, h('strong', {}, 'This run worked on one thread'), h('p', {}, rich(ONE_THREAD[state.oneThread]))) : null,
    state.status === 'done' ? producedBar(analysis, key, state) : null,
    h('div', { class: 'tabs', role: 'tablist' }, tabs.map((id) =>
      explained(h('button', { type: 'button', role: 'tab', 'aria-selected': String(analysis.tab === id), onclick: () => { analysis.tab = id; view.results(); } }, tabLabel(id, state)), TAB_MEANING[id]))),
    body);
  if (analysis.tab === 'messages') drawMessages(state);
  else if (analysis.tab === 'tables') fill(body, await fileView(app, analysis, written(analysis, key)));
  else if (analysis.tab === 'excluded') fill(body, excludedPanel(app, analysis, key, state, excludable));
  else {
    let drawn;
    try {
      drawn = await summary(app, analysis, key, state, excludable);
    } catch (error) {
      // A table the page does not read (one of an earlier version, say) is said, not drawn.
      if (!(error instanceof TableRefused)) throw error;
      drawn = h('p', { class: 'help' }, `The summary cannot be drawn: ${error.message}.`);
    }
    if (byId('tab-body') === body) fill(body, drawn ?? h('p', { class: 'empty' }, 'Nothing to summarise.'));
  }
}

/** A file shown as a table or as text, with the files of the step to choose from. */
async function fileView(app, analysis, paths = []) {
  const { view } = app;
  const all = [...new Set([...paths, analysis.shownFile].filter((path) => path && analysis.files.has(path)))];
  if (all.length === 0) return h('p', { class: 'empty' }, 'The step wrote no file.');
  if (!all.includes(analysis.shownFile)) analysis.shownFile = all[0];
  const blob = analysis.files.blob(analysis.shownFile);
  return h('div', {},
    h('div', { class: 'file-bar' },
      all.length > 1
        ? h('div', { class: 'segments', role: 'radiogroup', 'aria-label': 'File' }, all.map((path) =>
            h('label', {}, h('input', { type: 'radio', name: 'shown-file', checked: path === analysis.shownFile, onchange: () => { analysis.shownFile = path; view.results(); } }), h('span', {}, path))))
        : h('strong', {}, analysis.shownFile),
      h('button', { type: 'button', onclick: () => download(analysis.shownFile, blob) }, `Download (${sizeOf(blob.size)})`)),
    await preview(analysis.shownFile, blob, analysis.files.blob(`${analysis.shownFile}.gzi`) ?? null));
}
