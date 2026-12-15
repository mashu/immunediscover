// The results below the bench: the files a run wrote, a summary, the
// tables, what is excluded and the messages of the program.

import { byId, fill, h, rich } from './dom.js';
import { ONE_THREAD } from './engine.js';
import { countOf, nothing, tablesFor, withName } from './excluded.js';
import { excludedView } from './excludedview.js';
import { explained } from './explain.js';
import { knownAlleles } from './fasta.js';
import { download } from './files.js';
import { stepById } from './pipeline.js';
import { commandOfRun } from './railview.js';
import { messages, preview, summaryOf } from './results.js';
import { COMMANDS, SUMMED_UP, app, commandOf, isStep, stateOf } from './state.js';
import { besidePath, excludableOf, lateSteps, percentOf, resultPath, table } from './steps.js';
import { sizeOf } from './tables.js';
import { exclude, excludeAll, excludedChanged, regionsOfAlleles, run, runSeries } from './workflow.js';
import { zipOf } from './zip.js';

/**
 * Draw what the results show of what is excluded: the count on the tab
 * and, when it is open, the tab itself. A summary stays as it is: its
 * ticks are set, and what was opened in it stays open.
 */
export function drawExcluded() {
  const count = byId('excluded-count');
  if (count) {
    const out = countOf(app.runs.get(app.current)?.excluded);
    count.textContent = out > 0 ? String(out) : '';
    count.hidden = out === 0;
  }
  if (app.tab !== 'excluded') return;
  // The tick that was used keeps the focus, for whoever goes through the list with the keyboard.
  const focused = document.activeElement?.closest?.('.tick, .well-tick');
  const [name, kind] = [focused?.dataset.name, focused?.className.split(' ')[0]];
  drawResults().then(() => {
    if (name) [...byId('results').querySelectorAll(`.${kind}`)].find((tick) => tick.dataset.name === name)?.querySelector('input').focus({ preventScroll: true });
  });
}

/** The tab "Excluded" of a step. */
export function excludedPanel(key, state, list) {
  const result = resultPath(key);
  const { includedFile, excludedFile } = tablesFor(result);
  const what = { [includedFile]: 'what the steps after this one read', [excludedFile]: 'the rows of what is excluded' };
  return excludedView({
    step: stepById(key), choice: state.excluded, list,
    written: state.sorted, writing: app.excluding === key,
    files: Object.keys(what).filter((path) => app.files.has(path)).map((path) => ({ path, blob: app.files.blob(path), what: what[path] })),
    late: lateSteps().map((id) => stepById(id)),
    find: app.find,
    toggle: (kind, name, out) => exclude(key, kind, name, out),
    toggleAll: (kind, names, out) => {
      for (const name of names) state.excluded = withName(state.excluded, kind, name, out);
      excludedChanged();
    },
    bringBack: () => {
      state.excluded = nothing();
      excludedChanged();
    },
    runLate: () => {
      app.series.chosen = new Set(lateSteps());
      runSeries();
    },
    download,
    icon: downloadIcon,
    setFind: (kind, text) => {
      app.find[kind] = text;
      drawResults().then(() => {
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
export function producedBar(key, state) {
  // The result first, then what was written beside it.
  const main = isStep(key) ? resultPath(key) : null;
  const files = state.produced.filter((path) => app.files.has(path)).sort((a, b) => Number(b === main) - Number(a === main))
    .map((path) => ({ path, blob: app.files.blob(path) }));
  if (files.length === 0) return null;
  return h('div', { class: 'produced' },
    explained(h('span', { class: 'produced-title' }, files.length === 1 ? 'Written by this run' : `Written by this run: ${files.length} files`), 'The files the last run of this step wrote. They are also listed under Files, on the left.'),
    h('ul', {}, files.map((file) => h('li', {},
      h('button', { type: 'button', class: 'download', title: `Download ${file.path}`, onclick: () => download(file.path, file.blob) },
        downloadIcon(), h('span', {}, file.path), h('small', {}, sizeOf(file.blob.size)))))),
    files.length > 1 ? h('button', { type: 'button', class: 'quiet', onclick: (event) => downloadAll(`immunediscover-${commandOfRun(key).replace(/ /g, '-')}`, files, event.currentTarget) }, 'All as .zip') : null);
}

export function drawMessages(state) {
  const host = byId('tab-body');
  if (!host) return;
  const old = host.querySelector('.messages');
  const atEnd = !old || old.scrollTop + old.clientHeight >= old.scrollHeight - 24;
  const drawn = messages(state.screen);
  fill(host, drawn);
  if (atEnd) drawn.scrollTop = drawn.scrollHeight;
}

export const TAB_MEANING = {
  summary: 'Figures and charts made from the tables this run wrote.',
  tables: 'The files this run wrote, to look at and to download.',
  excluded: 'Donors and alleles left out of the steps that follow this one.',
  messages: 'What the program said while it ran, as a terminal would show it: counts, warnings and how long each stretch took.',
};

export async function drawResults() {
  const host = byId('results');
  const key = app.current;
  if (key === COMMANDS) {
    fill(host);
    return;
  }
  const state = stateOf(key);
  if (!state.screen) {
    fill(host, app.shownFile && app.tab === 'tables' ? await fileView() : h('p', { class: 'empty' }, 'Results appear here when the step has run: a summary, the tables it wrote and the messages of the program.'));
    return;
  }
  const excludable = isStep(key) ? await excludableOf(key) : null;
  if (app.current !== key) return;
  const out = countOf(state.excluded);
  const tabs = [
    isStep(key) && SUMMED_UP.has(key) && state.status === 'done' ? ['summary', 'Summary'] : null,
    state.produced.length > 0 || (app.shownFile && app.tab === 'tables') ? ['tables', 'Tables'] : null,
    excludable ? ['excluded', ['Excluded', h('span', { class: 'tab-count', id: 'excluded-count', hidden: out === 0 }, out > 0 ? String(out) : '')]] : null,
    ['messages', 'Messages'],
  ].filter(Boolean);
  if (!tabs.some(([id]) => id === app.tab)) app.tab = tabs[0][0];
  const body = h('div', { id: 'tab-body', class: 'tab-body', role: 'tabpanel' });
  fill(host,
    state.status === 'failed' ? h('div', { class: 'banner error', role: 'alert' }, h('strong', {}, 'The step stopped with an error'), h('pre', {}, state.error)) : null,
    state.status === 'done' && state.tooFew ? h('div', { class: 'banner error', role: 'alert' },
      h('strong', {}, `The step failed: only ${percentOf(state.tooFew.share)} ${state.tooFew.what}`),
      h('p', {}, 'A step that lets fewer than half through counts as failed, and the steps ticked after it are not run. Its result is there to look at: the summary and the messages say where the rest went. Change the settings and run the step again, or go on with what there is by running the next step yourself.')) : null,
    state.oneThread ? h('div', { class: 'banner note' }, h('strong', {}, 'This run worked on one thread'), h('p', {}, rich(ONE_THREAD[state.oneThread]))) : null,
    state.status === 'done' ? producedBar(key, state) : null,
    h('div', { class: 'tabs', role: 'tablist' }, tabs.map(([id, label]) =>
      explained(h('button', { type: 'button', role: 'tab', 'aria-selected': String(app.tab === id), onclick: () => { app.tab = id; drawResults(); } }, label), TAB_MEANING[id]))),
    body);
  if (app.tab === 'messages') drawMessages(state);
  else if (app.tab === 'tables') fill(body, await fileView(state.produced));
  else if (app.tab === 'excluded') fill(body, excludedPanel(key, state, excludable));
  else {
    const summary = await summaryOf(key, {
      model: app.model, resultPath, table,
      // A table the step wrote beside its result; one it did not write is empty.
      beside: (ending) => table(besidePath(key, ending)),
      values: stateOf(key).values,
      // Run the step again with some of its options set anew: `{ long: value }`.
      again: (options) => {
        for (const [long, value] of Object.entries(options)) {
          const id = commandOf(key).arguments.find((argument) => argument.long === long)?.id;
          if (id) stateOf(key).values[id] = value;
        }
        run(key);
      },
      // The known alleles the step was run with, to lay new sequences beside (`knownAlleles`).
      database: async () => {
        const path = stateOf(key).values.fasta;
        const file = path && app.files.all.get(path);
        return file ? knownAlleles(path, file.blob) : { alleles: null, why: null };
      },
      // The regions of those alleles, to mark them where a sequence differs.
      regions: () => regionsOfAlleles(stateOf(key).values.fasta),
      // The ticks that exclude an allele from what the step passes on.
      exclusion: excludable ? { isOut: (kind, name) => state.excluded[kind].includes(name), toggle: (kind, name, isOut) => exclude(key, kind, name, isOut), setAll: (kind, names, isOut) => excludeAll(key, kind, names, isOut) } : null,
    });
    if (byId('tab-body') === body) fill(body, summary ?? h('p', { class: 'empty' }, 'Nothing to summarise.'));
  }
}

/** A file shown as a table or as text, with the files of the step to choose from. */
export async function fileView(paths = []) {
  const all = [...new Set([...paths, app.shownFile].filter((path) => path && app.files.has(path)))];
  if (all.length === 0) return h('p', { class: 'empty' }, 'The step wrote no file.');
  if (!all.includes(app.shownFile)) app.shownFile = all[0];
  const blob = app.files.blob(app.shownFile);
  return h('div', {},
    h('div', { class: 'file-bar' },
      all.length > 1
        ? h('div', { class: 'segments', role: 'radiogroup', 'aria-label': 'File' }, all.map((path) =>
            h('label', {}, h('input', { type: 'radio', name: 'shown-file', checked: path === app.shownFile, onchange: () => { app.shownFile = path; drawResults(); } }), h('span', {}, path))))
        : h('strong', {}, app.shownFile),
      h('button', { type: 'button', onclick: () => download(app.shownFile, blob) }, `Download (${sizeOf(blob.size)})`)),
    await preview(app.shownFile, blob, app.files.blob(`${app.shownFile}.gzi`) ?? null));
}
