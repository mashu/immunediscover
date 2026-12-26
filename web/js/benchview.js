// The bench: the form of the current step, or the list of all commands,
// and the plate beside it. Every function takes the parts of the page
// (`app` in main.js).

import { chooseFiles, loadExample } from './adding.js';
import { isBuiltIn } from './database.js';
import { byId, fill, h, tip } from './dom.js';
import { heldBackSaid } from './excluded.js';
import { tickFor } from './excludedview.js';
import { explained } from './explain.js';
import { form } from './forms.js';
import { NOTES, NOT_IN_A_BROWSER, STEPS, stepById } from './pipeline.js';
import { plateView } from './plateview.js';
import { commandLine, commandName, typed } from './spec.js';
import { COMMANDS, isStep } from './state.js';
import { excludedDonors, heldBackFrom, resultPath, suggestInputs, writtenBy } from './steps.js';

/**
 * What the line beside the button that runs a step or command says:
 * nothing while it runs or when it can run, else what keeps it. `missing`
 * are the arguments it still lacks (`commandLine`); `busy` whether the
 * program was running something when the form was drawn.
 */
export function runHint(analysis, key, missing, busy = analysis.busy) {
  if (analysis.running === key) return '';
  if (busy) return 'Another step is running.';
  if (missing.length === 0) return '';
  // A step that has a result and passes nothing on.
  const held = heldBackFrom(analysis, key, missing);
  if (held) return heldBackSaid(stepById(held.step).name, held.error);
  // What a ticked step before this one writes is there once the ticked steps are run.
  const later = missing.filter((argument) => writtenBy(analysis, key, argument));
  if (later.length === missing.length) return `Runs after “${writtenBy(analysis, key, later[0])}” when the ticked steps are run.`;
  const step = isStep(key) ? stepById(key) : null;
  return `Still needed: ${missing.filter((argument) => !later.includes(argument)).map((argument) => step?.inputs?.[argument.id]?.label ?? argument.value_name.toLowerCase()).join(', ')}.`;
}

function welcome(app) {
  return h('div', { class: 'welcome' },
    h('h1', {}, 'From the reads of a plate to the alleles of every donor'),
    h('p', {}, 'immunediscover runs here, in this browser tab. Your reads are opened by the page and worked on by your own computer; nothing is sent anywhere.'),
    h('p', {}, 'Add the reads of your plate and its index sheet, or start at a later step with a table you already have. Known alleles for human IGH come with the page; for other genes, add your own.'),
    h('div', { class: 'actions' },
      h('button', { type: 'button', class: 'primary', onclick: () => chooseFiles(app.page) }, 'Add your files')),
    h('p', { class: 'example' }, 'Only looking around? ',
      h('button', { type: 'button', class: 'link', onclick: () => loadExample(app) }, 'Load the example plate'),
      ', a made-up one, and run the steps on it.'));
}

function drawCommandList(app) {
  const { spec } = app.page;
  const groups = spec.commands.filter((command) => command.group);
  const stepCommands = new Map(STEPS.map((step) => [step.command, step]));
  return h('div', { class: 'command-list' },
    h('h1', {}, 'All commands'),
    h('p', { class: 'lead' }, 'Everything the program can do, with every option. The steps on the left are the commands of the usual work, in their order.'),
    groups.map((group) => h('section', {},
      h('h2', {}, group.path[0]),
      h('p', {}, group.about),
      h('ul', {}, spec.commands
        .filter((command) => !command.group && command.path[0] === group.path[0])
        .map((command) => {
          const name = commandName(command);
          const step = stepCommands.get(name);
          return h('li', {},
            h('button', { type: 'button', class: 'command-link', onclick: () => app.view.show(step ? step.id : `cmd:${name}`) }, command.path.slice(1).join(' ')),
            h('span', {}, command.about, step ? ' (a step on the left)' : ''));
        })))),
    Object.entries(NOT_IN_A_BROWSER).map(([name, why]) => h('p', { class: 'help' }, `Not offered here: ${name}. ${why}`)));
}

/**
 * The form of the step or command `key`, with what the program uses for
 * a field left empty; `update()` brings the command line and the hint
 * under it up to date.
 */
function stepForm(app, key, update) {
  const { page, view } = app;
  const { analysis } = page;
  const step = isStep(key) ? stepById(key) : null;
  const command = analysis.commandOf(key);
  const state = analysis.runOf(key);
  // What the program uses for a field left empty, where a choice decides it.
  const usual = step?.usualValues && page.usual.get(step.id);
  const column = usual ? state.values[command.arguments.find((argument) => argument.long === step.usualValues.option).id] : null;
  return form({
    command, step, values: state.values, picked: state.picked,
    usual: usual ? (argument) => {
      const row = usual.get(argument.long);
      return row ? row[column ? `-g ${column}` : 'default'] : undefined;
    } : null,
    files: analysis.files.visible().filter((file) => file.from !== 'log').sort((a, b) => a.added - b.added),
    changed: ({ redraw } = {}) => {
      // Another choice of genes brings other known alleles with it.
      const chosen = JSON.stringify(state.values);
      suggestInputs(analysis);
      if (redraw || chosen !== JSON.stringify(state.values)) view.step();
      else update();
      // What the ticked steps still need may have been chosen just now.
      view.runTicked();
    },
    writtenBy: (argument) => writtenBy(analysis, key, argument),
    addFile: async () => (await chooseFiles(page))[0] ?? null,
  });
}

/** The command line the form is set to, to copy into a terminal. */
function terminalLine(line) {
  return h('div', { class: 'terminal-line' },
    explained(h('span', {}, 'The same in a terminal'), 'The command that does what the form above is set to, for the program installed on a computer. It gives the same tables.'),
    line,
    h('button', { type: 'button', class: 'link', onclick: (event) => {
      navigator.clipboard?.writeText(line.textContent);
      const button = event.currentTarget;
      button.textContent = 'Copied';
      setTimeout(() => { button.textContent = 'Copy'; }, 1500);
    } }, 'Copy'));
}

export function drawStep(app) {
  const { page, workflow } = app;
  const { analysis } = page;
  const host = byId('step');
  const key = analysis.current;
  if (key === COMMANDS) {
    fill(host, drawCommandList(app));
    return;
  }
  const step = isStep(key) ? stepById(key) : null;
  const command = analysis.commandOf(key);
  const state = analysis.runOf(key);
  // As they are now: the form stays as it was drawn until the run has ended.
  const [busy, running] = [page.busy, analysis.busy];
  const line = h('code', { class: 'command-line' });
  const hint = h('p', { class: 'run-hint' });
  const runButton = h('button', { type: 'button', class: 'primary', onclick: () => workflow.run(key) }, step?.verb ?? `Run ${command.path.join(' ')}`);
  const update = () => {
    const { args, missing } = commandLine(command, state.values);
    line.textContent = typed(args);
    runButton.disabled = busy || missing.length > 0;
    hint.textContent = runHint(analysis, key, missing, running);
  };
  const drawn = stepForm(app, key, update);
  update();
  const first = analysis.files.visible().every(isBuiltIn) && key === 'demultiplex';
  fill(host,
    first ? welcome(app) : null,
    h('header', { class: 'step-head' },
      h(first ? 'h2' : 'h1', {}, step?.name ?? command.path.join(' ')),
      h('p', { class: 'lead' }, step?.summary ?? command.about),
      NOTES[commandName(command)] ? h('p', { class: 'note' }, NOTES[commandName(command)]) : null),
    drawn,
    h('div', { class: 'run-bar' },
      runButton,
      analysis.running === key ? h('button', { type: 'button', onclick: () => workflow.stop() }, 'Stop') : null,
      analysis.running === key ? h('span', { class: 'working', role: 'status' }, h('i', { 'aria-hidden': 'true' }), 'Working') : null,
      hint),
    terminalLine(line));
}

export function drawPlate(app) {
  const { view, workflow } = app;
  const { analysis } = app.page;
  // A donor can be excluded from the plate at the step that is open, once it has a result with donors.
  const key = analysis.current;
  const state = isStep(key) ? analysis.runs.get(key) : null;
  const here = state?.status === 'done' && resultPath(analysis, key) && !['merge', 'haplotypes'].includes(key) ? state : null;
  fill(byId('plate-panel'), plateView({
    model: analysis.model,
    notes: analysis.plateNotes,
    ...analysis.plate,
    excluded: excludedDonors(analysis),
    donorTick: (well) => (here && well.donor
      ? tickFor('donors', well.donor, here.excluded.donors.includes(well.donor), (kind, name, out) => workflow.exclude(key, kind, name, out), { label: `Include this donor after “${stepById(key).name}”` })
      : null),
    change: (patch) => {
      Object.assign(analysis.plate, patch, { animate: false });
      tip.hide();
      const focused = document.activeElement?.getAttribute?.('aria-label');
      view.plate();
      if (focused) [...byId('plate-panel').querySelectorAll('[aria-label]')].find((element) => element.getAttribute('aria-label') === focused)?.focus();
    },
  }));
}
