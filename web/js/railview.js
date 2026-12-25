// The rail beside the work: the name of the plate, the steps, the run of
// the ticked steps and the files. Every function takes the parts of the
// page (`app` in main.js); the words of a step's note and of the run of
// the ticked steps are worked out apart from the drawing.

import { genomeLabel, isBuiltIn, isGenome } from './database.js';
import { byId, fill, h } from './dom.js';
import { countOf, heldBackSaid } from './excluded.js';
import { explained } from './explain.js';
import { MANY_FILES, download, findFiles, foldKey, groupFiles, isUnfolded } from './files.js';
import { STEPS, stepById, stepCommandOf, stepNameOf } from './pipeline.js';
import { downloadAll, downloadIcon } from './resultsview.js';
import { orderOf, resultName } from './series.js';
import { isStep } from './state.js';
import { lackingOfTicked, lateSteps, namePlate } from './steps.js';
import { percentOf, sizeOf } from './tables.js';

const STATUS_WORDS = { idle: 'not run yet', running: 'running', done: 'done', failed: 'stopped with an error' };

/** The note under the name of a step in the list: how it stands. `late` says that it is out of date. */
export function stepNote(step, state, late) {
  const out = countOf(state.excluded);
  if (late) return 'out of date: run it again';
  if (state.status === 'done' && state.tooFew) return `failed: only ${percentOf(state.tooFew.share)} came through`;
  if (state.status === 'done' && state.seconds !== null) return `done in ${state.seconds < 10 ? state.seconds.toFixed(1) : Math.round(state.seconds)} s${out > 0 ? `, ${out} excluded` : ''}`;
  return step.optional && state.status === 'idle' ? step.optional : STATUS_WORDS[state.status];
}

/** How the last run of the ticked steps ended, in words: `{ text, bad }`, or null when there was none. */
export function seriesSaid(series) {
  const outcome = series.outcome;
  if (!outcome) return null;
  if (outcome.kind === 'done') return { text: series.order.length === 1 ? 'The ticked step is done.' : `The ${series.order.length} ticked steps are done. Open a step to see its results.`, bad: false };
  const name = stepById(outcome.step).name;
  const { held } = outcome;
  const what = {
    stopped: () => `Stopped at “${name}”.`,
    failed: () => `Stopped at “${name}”: the step ended with an error.`,
    few: () => `Stopped at “${name}”: only ${percentOf(outcome.share)} ${outcome.what}.`,
    lacking: () => `Stopped before “${name}”: ${held ? heldBackSaid(stepById(held.step).name, held.error) : 'it lacks something it needs.'}`,
    outdated: () => `Stopped before “${name}”: this tab is of an earlier version of the page.`,
  }[outcome.kind]();
  return { text: `${what} The steps after it were not run.`, bad: outcome.kind !== 'stopped' };
}

export function drawSteps(app) {
  const { view } = app;
  const { analysis } = app.page;
  const series = analysis.series;
  const late = new Set(lateSteps(analysis));
  fill(byId('steps'), STEPS.map((step) => {
    const state = analysis.runOf(step.id);
    const tick = h('input', {
      type: 'checkbox', checked: series.chosen.has(step.id), disabled: series.running, 'aria-label': `Run “${step.name}” with the other ticked steps`,
      onchange: () => {
        series.tick(step.id, tick.checked);
        view.steps();
        view.step();
      },
    });
    const shown = state.status === 'done' && state.tooFew ? 'failed' : state.status;
    return h('li', { class: `step-item ${shown}${series.chosen.has(step.id) ? ' ticked' : ''}${late.has(step.id) ? ' late' : ''}` },
      explained(h('button', { type: 'button', 'aria-current': analysis.current === step.id ? 'step' : null, onclick: () => view.show(step.id) },
        h('span', { class: 'dot', 'aria-hidden': 'true' }),
        h('span', { class: 'step-name' }, step.name),
        h('span', { class: 'step-note' }, stepNote(step, state, late.has(step.id)))), step.summary, `${step.name}: immunediscover ${step.command}`),
      explained(h('label', { class: 'step-tick' }, tick), 'Tick the steps you want to run one after the other, then use the button under the list. A ticked step takes what the ticked step before it writes. You can also run every step on its own, as before.', 'Run in a row'));
  }));
  byId('all-commands').setAttribute('aria-current', String(!isStep(analysis.current)));
  view.runTicked();
}

/** What a step or a run of a command is called, and the command behind it. */
export const nameOfRun = (from) => (isStep(from) ? stepNameOf(from) : from.slice(4));
export const commandOfRun = (from) => (isStep(from) ? stepCommandOf(from) : from.slice(4));

/** What each group of the list of files holds. */
const GROUP_MEANING = {
  added: 'What you added to the page, and the files of the example. They are read where they are; the page changes none of them.',
  database: 'Alleles the page brings itself. A step uses them when you added no known alleles that fit it.',
  genomes: 'The human genome as UCSC serves it, with its latest patches. The page does not hold it: the step “Locate on the genome” fetches the regions with immunoglobulin genes from it, a megabyte or less.',
  prepared: 'Reads made ready for the analysis: merged pairs, and the table of reads with their well and donor.',
  results: 'The tables every other step and command wrote, step by step.',
  log: 'Every command the page ran, with its messages: what a terminal would have shown.',
};

export function drawFiles(app) {
  const { page, view } = app;
  const { analysis } = page;
  const files = analysis.files.visible();
  const all = groupFiles(files, { commandOf: commandOfRun, nameOf: nameOfRun });
  // With many files, one is found by its name; what is looked for is shown unfolded.
  const find = byId('find-file');
  find.hidden = files.length < MANY_FILES;
  const query = find.hidden ? '' : find.value.trim();
  const groups = findFiles(all, query);
  const looking = query !== '';
  const fold = (group, part, title, count) => {
    const open = looking || isUnfolded(page.folds, group, part);
    return h('button', {
      type: 'button', class: 'fold', 'aria-expanded': String(open), disabled: looking,
      onclick: () => { page.folds.set(foldKey(group, part), !open); view.files(); },
    }, h('span', { class: 'chevron', 'aria-hidden': 'true' }), title, h('span', { class: 'fold-count' }, String(count)));
  };
  const builtIn = (file) => page.builtIn?.files.find((entry) => entry.path === file.path);
  const noteOf = (file) => [sizeOf(file.blob.size), file.from === 'example' ? 'example' : file.from === 'log' ? 'every run of this page' : isBuiltIn(file) ? `${builtIn(file)?.alleles} human ${builtIn(file)?.genes} alleles` : null].filter(Boolean).join(', ');
  // A genome is not a file of the page: there is nothing to show, download or remove.
  const genomeRow = (file) => h('li', {}, h('span', { class: 'file-name plain' }, genomeLabel(file.path)), h('span', { class: 'file-note' }, 'read in stretches, not downloaded'));
  const row = (file) => isGenome(file) ? genomeRow(file) : h('li', {},
    h('button', { type: 'button', class: 'file-name', title: 'Show this file', onclick: () => view.showFile(file.path) }, file.path),
    h('span', { class: 'file-note' }, noteOf(file)),
    h('span', { class: 'file-actions' },
      h('button', { type: 'button', class: 'icon download', onclick: () => download(file.path, file.blob), 'aria-label': `Download ${file.path}`, title: 'Download' }, downloadIcon()),
      // The alleles of the page stay: they are what a step falls back on.
      isBuiltIn(file) ? null : h('button', { type: 'button', class: 'icon', onclick: () => { analysis.files.remove(file.path); }, 'aria-label': `Remove ${file.path}`, title: 'Remove from this page' },
        h('svg', { viewBox: '0 0 16 16', 'aria-hidden': 'true' }, h('path', { d: 'M4 4l8 8M12 4l-8 8' })))));
  const about = page.builtIn?.about;
  const zipNames = { added: 'immunediscover-added-files', database: about ? `${about.name}-${about.data_version}-human-IGH` : 'known-alleles', prepared: 'immunediscover-prepared-reads', results: 'immunediscover-results' };
  const aboutOf = (group) => (group.id === 'database' && about
    ? h('p', { class: 'file-group-about' },
      h('a', { href: about.address, target: '_blank', rel: 'noopener' }, about.name), ` ${about.data_version}`,
      `, used when you add no alleles of your own. Cite ${about.cite}; not for commercial use (${about.licence}).`)
    : null);
  fill(byId('files'), groups.map((group) => {
    const all = group.parts.flatMap((part) => part.files);
    const open = looking || isUnfolded(page.folds, group);
    return h('section', { class: `file-group ${group.id}` },
      h('div', { class: 'file-group-head' },
        h('h3', {}, fold(group, null, explained(h('span', {}, group.title), GROUP_MEANING[group.id]), all.length)),
        // Beside an open group: folded, its name has the line to itself.
        open && all.length > 1 && group.id !== 'genomes' ? h('button', { type: 'button', class: 'quiet', title: `Download the ${all.length} files as one .zip`, onclick: (event) => downloadAll(zipNames[group.id], all, event.currentTarget) }, 'All as .zip') : null),
      open ? [
        looking ? null : aboutOf(group),
        group.parts.map((part) => [
          part.title ? h('h4', {}, fold(group, part, part.title, part.files.length)) : null,
          !part.title || looking || isUnfolded(page.folds, group, part) ? h('ul', {}, part.files.map(row)) : null,
        ]),
      ] : null);
  }), looking && groups.length === 0 ? h('p', { class: 'files-none' }, `No file has “${query}” in its name.`) : null);
  byId('files-empty').hidden = files.some((file) => !isBuiltIn(file));
  byId('load-example').hidden = files.some((file) => file.from === 'example');
}

/** The field for the name of the plate, above the steps. */
export function drawPlateName(app) {
  const { view } = app;
  const { analysis } = app.page;
  const example = () => `${resultName(analysis.name || 'plate7', 'alleles.tsv')}.gz`;
  const note = h('p', { class: 'help' });
  const say = () => {
    note.textContent = analysis.name
      ? `The files the steps write start with this name: ${example()}.`
      : `Optional. With a name, the files the steps write start with it: ${example()}.`;
  };
  say();
  fill(byId('plate-name'),
    h('label', { for: 'plate-name-input' }, 'Name of the plate'),
    h('input', {
      id: 'plate-name-input', type: 'text', placeholder: 'for example plate7', spellcheck: 'false', autocomplete: 'off', value: analysis.name,
      oninput: (event) => {
        namePlate(analysis, event.currentTarget.value);
        say();
        view.step();
        app.keeping.keepSoon();
      },
    }),
    note);
}

/**
 * Under the list of steps: the button that runs the ticked steps one
 * after the other, what they still need, and how the last such run went.
 * Without a tick there is only a line that says what the ticks are for.
 */
export function drawRunTicked(app) {
  const { page, view, workflow } = app;
  const { analysis } = page;
  const host = byId('run-ticked');
  const series = analysis.series;
  const ticked = orderOf(STEPS, series.chosen);
  const nameOf = (id) => stepById(id).name;
  const label = (step, argument) => step.inputs?.[argument.id]?.label ?? argument.value_name.toLowerCase();
  if (series.running) {
    fill(host,
      h('p', { class: 'run-ticked-now', role: 'status' }, h('i', { 'aria-hidden': 'true' }), `Step ${series.at + 1} of ${series.order.length}: ${nameOf(series.order[series.at])}`),
      h('button', { type: 'button', class: 'quiet', onclick: () => workflow.stop() }, 'Stop the run'));
    return;
  }
  const words = seriesSaid(series);
  const said = words ? h('p', { class: `run-ticked-said${words.bad ? ' bad' : ''}`, role: 'status' }, words.text) : null;
  if (ticked.length === 0) {
    fill(host, said, h('p', { class: 'run-ticked-hint' }, 'Tick steps to run them one after the other.'));
    return;
  }
  const lacking = lackingOfTicked(analysis);
  // The known alleles are chosen by the page where it can: say which, so
  // that the run is not started with others than meant.
  const alleles = new Map();
  for (const step of ticked) {
    for (const [id, input] of Object.entries(step.inputs)) {
      const path = analysis.runOf(step.id).values[id];
      if (input.byGene && path && !alleles.has(path)) alleles.set(path, step);
    }
  }
  fill(host,
    h('button', { type: 'button', class: 'run-ticked-button', disabled: page.busy || lacking.length > 0, onclick: () => workflow.runSeries() }, ticked.length === 1 ? 'Run the ticked step' : `Run the ${ticked.length} ticked steps`),
    lacking.length > 0 ? h('p', { class: 'run-ticked-hint' }, 'Still needed: ',
      lacking.map(({ step, lacking: needed }, at) => [at > 0 ? '; ' : null, h('button', { type: 'button', class: 'link', onclick: () => view.show(step.id) }, `${needed.map((argument) => label(step, argument)).join(', ')} (${step.name})`)]), '.') : null,
    alleles.size > 0 ? h('p', { class: 'run-ticked-hint' }, 'Known alleles: ',
      [...alleles].map(([path, step], at) => [at > 0 ? ', ' : null, h('button', { type: 'button', class: 'link', title: `Change in “${step.name}”`, onclick: () => view.show(step.id) }, path)]), '.') : null,
    said);
}
