// The rail beside the work: the name of the plate, the steps, the run of
// the ticked steps and the files.

import { drawStep } from './benchview.js';
import { genomeLabel, isBuiltIn, isGenome } from './database.js';
import { byId, fill, h } from './dom.js';
import { countOf } from './excluded.js';
import { explained } from './explain.js';
import { MANY_FILES, download, findFiles, foldKey, groupFiles, isUnfolded } from './files.js';
import { keepSoon } from './keeping.js';
import { STEPS, stepById, stepCommandOf, stepNameOf } from './pipeline.js';
import { downloadAll, downloadIcon } from './resultsview.js';
import { orderOf, resultName } from './series.js';
import { app, isStep, stateOf } from './state.js';
import { lackingOfTicked, lateSteps, namePlate, percentOf } from './steps.js';
import { sizeOf } from './tables.js';
import { show, showFile } from './view.js';
import { runSeries } from './workflow.js';

export function drawSteps() {
  const words = { idle: 'not run yet', running: 'running', done: 'done', failed: 'stopped with an error' };
  const series = app.series;
  const late = new Set(lateSteps());
  fill(byId('steps'), STEPS.map((step) => {
    const state = stateOf(step.id);
    const out = countOf(state.excluded);
    const note = late.has(step.id) ? 'out of date: run it again'
      : state.status === 'done' && state.tooFew ? `failed: only ${percentOf(state.tooFew.share)} came through`
      : state.status === 'done' && state.seconds !== null ? `done in ${state.seconds < 10 ? state.seconds.toFixed(1) : Math.round(state.seconds)} s${out > 0 ? `, ${out} excluded` : ''}` : step.optional && state.status === 'idle' ? step.optional : words[state.status];
    const tick = h('input', {
      type: 'checkbox', checked: series.chosen.has(step.id), disabled: series.running, 'aria-label': `Run “${step.name}” with the other ticked steps`,
      onchange: () => {
        if (tick.checked) series.chosen.add(step.id);
        else series.chosen.delete(step.id);
        series.outcome = null;
        drawSteps();
        drawStep();
      },
    });
    const shown = state.status === 'done' && state.tooFew ? 'failed' : state.status;
    return h('li', { class: `step-item ${shown}${series.chosen.has(step.id) ? ' ticked' : ''}${late.has(step.id) ? ' late' : ''}` },
      explained(h('button', { type: 'button', 'aria-current': app.current === step.id ? 'step' : null, onclick: () => show(step.id) },
        h('span', { class: 'dot', 'aria-hidden': 'true' }),
        h('span', { class: 'step-name' }, step.name),
        h('span', { class: 'step-note' }, note)), step.summary, `${step.name}: immunediscover ${step.command}`),
      explained(h('label', { class: 'step-tick' }, tick), 'Tick the steps you want to run one after the other, then use the button under the list. A ticked step takes what the ticked step before it writes. You can also run every step on its own, as before.', 'Run in a row'));
  }));
  byId('all-commands').setAttribute('aria-current', String(!isStep(app.current)));
  drawRunTicked();
}

/** What a step or a run of a command is called, and the command behind it. */
export const nameOfRun = (from) => (isStep(from) ? stepNameOf(from) : from.slice(4));
export const commandOfRun = (from) => (isStep(from) ? stepCommandOf(from) : from.slice(4));

/** What each group of the list of files holds. */
export const GROUP_MEANING = {
  added: 'What you added to the page, and the files of the example. They are read where they are; the page changes none of them.',
  database: 'Alleles the page brings itself. A step uses them when you added no known alleles that fit it.',
  genomes: 'The human genome as UCSC serves it, with its latest patches. The page does not hold it: the step “Locate on the genome” fetches the regions with immunoglobulin genes from it, a megabyte or less.',
  prepared: 'Reads made ready for the analysis: merged pairs, and the table of reads with their well and donor.',
  results: 'The tables every other step and command wrote, step by step.',
  log: 'Every command the page ran, with its messages: what a terminal would have shown.',
};

export function drawFiles() {
  const files = app.files.visible();
  const all = groupFiles(files, { commandOf: commandOfRun, nameOf: nameOfRun });
  // With many files, one is found by its name; what is looked for is shown unfolded.
  const find = byId('find-file');
  find.hidden = files.length < MANY_FILES;
  const query = find.hidden ? '' : find.value.trim();
  const groups = findFiles(all, query);
  const looking = query !== '';
  const fold = (group, part, title, count) => {
    const open = looking || isUnfolded(app.folds, group, part);
    return h('button', {
      type: 'button', class: 'fold', 'aria-expanded': String(open), disabled: looking,
      onclick: () => { app.folds.set(foldKey(group, part), !open); drawFiles(); },
    }, h('span', { class: 'chevron', 'aria-hidden': 'true' }), title, h('span', { class: 'fold-count' }, String(count)));
  };
  const builtIn = (file) => app.builtIn?.files.find((entry) => entry.path === file.path);
  const noteOf = (file) => [sizeOf(file.blob.size), file.from === 'example' ? 'example' : file.from === 'log' ? 'every run of this page' : isBuiltIn(file) ? `${builtIn(file)?.alleles} human ${builtIn(file)?.genes} alleles` : null].filter(Boolean).join(', ');
  // A genome is not a file of the page: there is nothing to show, download or remove.
  const genomeRow = (file) => h('li', {}, h('span', { class: 'file-name plain' }, genomeLabel(file.path)), h('span', { class: 'file-note' }, 'read in stretches, not downloaded'));
  const row = (file) => isGenome(file) ? genomeRow(file) : h('li', {},
    h('button', { type: 'button', class: 'file-name', title: 'Show this file', onclick: () => showFile(file.path) }, file.path),
    h('span', { class: 'file-note' }, noteOf(file)),
    h('span', { class: 'file-actions' },
      h('button', { type: 'button', class: 'icon download', onclick: () => download(file.path, file.blob), 'aria-label': `Download ${file.path}`, title: 'Download' }, downloadIcon()),
      // The alleles of the page stay: they are what a step falls back on.
      isBuiltIn(file) ? null : h('button', { type: 'button', class: 'icon', onclick: () => { app.files.remove(file.path); }, 'aria-label': `Remove ${file.path}`, title: 'Remove from this page' },
        h('svg', { viewBox: '0 0 16 16', 'aria-hidden': 'true' }, h('path', { d: 'M4 4l8 8M12 4l-8 8' })))));
  const about = app.builtIn?.about;
  const zipNames = { added: 'immunediscover-added-files', database: about ? `${about.name}-${about.data_version}-human-IGH` : 'known-alleles', prepared: 'immunediscover-prepared-reads', results: 'immunediscover-results' };
  const aboutOf = (group) => (group.id === 'database' && about
    ? h('p', { class: 'file-group-about' },
      h('a', { href: about.address, target: '_blank', rel: 'noopener' }, about.name), ` ${about.data_version}`,
      `, used when you add no alleles of your own. Cite ${about.cite}; not for commercial use (${about.licence}).`)
    : null);
  fill(byId('files'), groups.map((group) => {
    const all = group.parts.flatMap((part) => part.files);
    const open = looking || isUnfolded(app.folds, group);
    return h('section', { class: `file-group ${group.id}` },
      h('div', { class: 'file-group-head' },
        h('h3', {}, fold(group, null, explained(h('span', {}, group.title), GROUP_MEANING[group.id]), all.length)),
        // Beside an open group: folded, its name has the line to itself.
        open && all.length > 1 && group.id !== 'genomes' ? h('button', { type: 'button', class: 'quiet', title: `Download the ${all.length} files as one .zip`, onclick: (event) => downloadAll(zipNames[group.id], all, event.currentTarget) }, 'All as .zip') : null),
      open ? [
        looking ? null : aboutOf(group),
        group.parts.map((part) => [
          part.title ? h('h4', {}, fold(group, part, part.title, part.files.length)) : null,
          !part.title || looking || isUnfolded(app.folds, group, part) ? h('ul', {}, part.files.map(row)) : null,
        ]),
      ] : null);
  }), looking && groups.length === 0 ? h('p', { class: 'files-none' }, `No file has “${query}” in its name.`) : null);
  byId('files-empty').hidden = files.some((file) => !isBuiltIn(file));
  byId('load-example').hidden = files.some((file) => file.from === 'example');
}

/** The field for the name of the plate, above the steps. */
export function drawPlateName() {
  const example = () => `${resultName(app.name || 'plate7', 'alleles.tsv')}.gz`;
  const note = h('p', { class: 'help' });
  const say = () => {
    note.textContent = app.name
      ? `The files the steps write start with this name: ${example()}.`
      : `Optional. With a name, the files the steps write start with it: ${example()}.`;
  };
  say();
  fill(byId('plate-name'),
    h('label', { for: 'plate-name-input' }, 'Name of the plate'),
    h('input', {
      id: 'plate-name-input', type: 'text', placeholder: 'for example plate7', spellcheck: 'false', autocomplete: 'off', value: app.name,
      oninput: (event) => {
        namePlate(event.currentTarget.value);
        say();
        drawStep();
        keepSoon();
      },
    }),
    note);
}

/**
 * Under the list of steps: the button that runs the ticked steps one
 * after the other, what they still need, and how the last such run went.
 * Without a tick there is only a line that says what the ticks are for.
 */
export function drawRunTicked() {
  const host = byId('run-ticked');
  const series = app.series;
  const ticked = orderOf(STEPS, series.chosen);
  const nameOf = (id) => stepById(id).name;
  const label = (step, argument) => step.inputs?.[argument.id]?.label ?? argument.value_name.toLowerCase();
  if (series.running) {
    fill(host,
      h('p', { class: 'run-ticked-now', role: 'status' }, h('i', { 'aria-hidden': 'true' }), `Step ${series.at + 1} of ${series.order.length}: ${nameOf(series.order[series.at])}`),
      h('button', { type: 'button', class: 'quiet', onclick: () => app.engine.stop() }, 'Stop the run'));
    return;
  }
  const outcome = series.outcome;
  const said = !outcome ? null
    : outcome.kind === 'done' ? h('p', { class: 'run-ticked-said', role: 'status' }, series.order.length === 1 ? 'The ticked step is done.' : `The ${series.order.length} ticked steps are done. Open a step to see its results.`)
      : h('p', { class: `run-ticked-said${outcome.kind === 'stopped' ? '' : ' bad'}`, role: 'status' },
        outcome.kind === 'stopped' ? `Stopped at “${nameOf(outcome.step)}”.` : outcome.kind === 'lacking' ? `Stopped before “${nameOf(outcome.step)}”: it lacks something it needs.` : outcome.kind === 'few' ? `Stopped at “${nameOf(outcome.step)}”: ${outcome.said}.` : `Stopped at “${nameOf(outcome.step)}”: the step ended with an error.`,
        ' The steps after it were not run.');
  if (ticked.length === 0) {
    fill(host, said, h('p', { class: 'run-ticked-hint' }, 'Tick steps to run them one after the other.'));
    return;
  }
  const lacking = lackingOfTicked();
  // The known alleles are chosen by the page where it can: say which, so
  // that the run is not started with others than meant.
  const alleles = new Map();
  for (const step of ticked) {
    for (const [id, input] of Object.entries(step.inputs)) {
      const path = stateOf(step.id).values[id];
      if (input.byGene && path && !alleles.has(path)) alleles.set(path, step);
    }
  }
  fill(host,
    h('button', { type: 'button', class: 'run-ticked-button', disabled: app.running !== null || lacking.length > 0, onclick: runSeries }, ticked.length === 1 ? 'Run the ticked step' : `Run the ${ticked.length} ticked steps`),
    lacking.length > 0 ? h('p', { class: 'run-ticked-hint' }, 'Still needed: ',
      lacking.map(({ step, lacking: needed }, at) => [at > 0 ? '; ' : null, h('button', { type: 'button', class: 'link', onclick: () => show(step.id) }, `${needed.map((argument) => label(step, argument)).join(', ')} (${step.name})`)]), '.') : null,
    alleles.size > 0 ? h('p', { class: 'run-ticked-hint' }, 'Known alleles: ',
      [...alleles].map(([path, step], at) => [at > 0 ? ', ' : null, h('button', { type: 'button', class: 'link', title: `Change in “${step.name}”`, onclick: () => show(step.id) }, path)]), '.') : null,
    said);
}
