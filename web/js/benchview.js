// The bench: the form of the current step, or the list of all commands,
// and the plate beside it.

import { chooseFiles, loadExample } from './adding.js';
import { isBuiltIn } from './database.js';
import { byId, fill, h, tip } from './dom.js';
import { tickFor } from './excludedview.js';
import { explained } from './explain.js';
import { form } from './forms.js';
import { NOTES, NOT_IN_A_BROWSER, STEPS, stepById } from './pipeline.js';
import { plateView } from './plateview.js';
import { drawRunTicked } from './railview.js';
import { commandLine, commandName, typed } from './spec.js';
import { COMMANDS, app, commandOf, isStep, stateOf } from './state.js';
import { excludedDonors, resultPath, suggestInputs, writtenBy } from './steps.js';
import { show } from './view.js';
import { exclude, run } from './workflow.js';

export function welcome() {
  return h('div', { class: 'welcome' },
    h('h1', {}, 'From the reads of a plate to the alleles of every donor'),
    h('p', {}, 'immunediscover runs here, in this browser tab. Your reads are opened by the page and worked on by your own computer; nothing is sent anywhere.'),
    h('p', {}, 'Add the reads of your plate and its index sheet, or start at a later step with a table you already have. Known alleles for human IGH come with the page; for other genes, add your own.'),
    h('div', { class: 'actions' },
      h('button', { type: 'button', class: 'primary', onclick: () => chooseFiles() }, 'Add your files')),
    h('p', { class: 'example' }, 'Only looking around? ',
      h('button', { type: 'button', class: 'link', onclick: loadExample }, 'Load the example plate'),
      ', a made-up one, and run the steps on it.'));
}

export function drawCommandList() {
  const groups = app.spec.commands.filter((command) => command.group);
  const stepCommands = new Map(STEPS.map((step) => [step.command, step]));
  return h('div', { class: 'command-list' },
    h('h1', {}, 'All commands'),
    h('p', { class: 'lead' }, 'Everything the program can do, with every option. The steps on the left are seven of these commands in their usual order.'),
    groups.map((group) => h('section', {},
      h('h2', {}, group.path[0]),
      h('p', {}, group.about),
      h('ul', {}, app.spec.commands
        .filter((command) => !command.group && command.path[0] === group.path[0])
        .map((command) => {
          const name = commandName(command);
          const step = stepCommands.get(name);
          return h('li', {},
            h('button', { type: 'button', class: 'command-link', onclick: () => show(step ? step.id : `cmd:${name}`) }, command.path.slice(1).join(' ')),
            h('span', {}, command.about, step ? ' (a step on the left)' : ''));
        })))),
    Object.entries(NOT_IN_A_BROWSER).map(([name, why]) => h('p', { class: 'help' }, `Not offered here: ${name}. ${why}`)));
}

export function drawStep() {
  const host = byId('step');
  const key = app.current;
  if (key === COMMANDS) {
    fill(host, drawCommandList());
    return;
  }
  const step = isStep(key) ? stepById(key) : null;
  const command = commandOf(key);
  const state = stateOf(key);
  const busy = app.running !== null;
  const line = h('code', { class: 'command-line' });
  const hint = h('p', { class: 'run-hint' });
  const runButton = h('button', { type: 'button', class: 'primary', onclick: () => run(key) }, step?.verb ?? `Run ${command.path.join(' ')}`);
  const update = () => {
    const { args, missing } = commandLine(command, state.values);
    line.textContent = typed(args);
    runButton.disabled = busy || missing.length > 0;
    // What a ticked step before this one writes is there once the ticked steps are run.
    const later = missing.filter((argument) => writtenBy(key, argument));
    hint.textContent = app.running === key ? '' : busy ? 'Another step is running.' : missing.length === 0 ? ''
      : later.length === missing.length ? `Runs after “${writtenBy(key, later[0])}” when the ticked steps are run.`
        : `Still needed: ${missing.filter((argument) => !later.includes(argument)).map((argument) => step?.inputs?.[argument.id]?.label ?? argument.value_name.toLowerCase()).join(', ')}.`;
  };
  // What the program uses for a field left empty, where a choice decides it.
  const usual = step?.usualValues && app.usual.get(step.id);
  const column = usual ? state.values[command.arguments.find((argument) => argument.long === step.usualValues.option).id] : null;
  const drawn = form({
    command, step, values: state.values, picked: state.picked,
    usual: usual ? (argument) => {
      const row = usual.get(argument.long);
      return row ? row[column ? `-g ${column}` : 'default'] : undefined;
    } : null,
    files: app.files.visible().filter((file) => file.from !== 'log').sort((a, b) => a.added - b.added),
    changed: ({ redraw } = {}) => {
      // Another choice of genes brings other known alleles with it.
      const chosen = JSON.stringify(state.values);
      suggestInputs();
      if (redraw || chosen !== JSON.stringify(state.values)) drawStep();
      else update();
      // What the ticked steps still need may have been chosen just now.
      drawRunTicked();
    },
    writtenBy: (argument) => writtenBy(key, argument),
    addFile: async () => (await chooseFiles())[0] ?? null,
  });
  update();
  const first = app.files.visible().every(isBuiltIn) && key === 'demultiplex';
  fill(host,
    first ? welcome() : null,
    h('header', { class: 'step-head' },
      h(first ? 'h2' : 'h1', {}, step?.name ?? command.path.join(' ')),
      h('p', { class: 'lead' }, step?.summary ?? command.about),
      NOTES[commandName(command)] ? h('p', { class: 'note' }, NOTES[commandName(command)]) : null),
    drawn,
    h('div', { class: 'run-bar' },
      runButton,
      app.running === key ? h('button', { type: 'button', onclick: () => app.engine.stop() }, 'Stop') : null,
      app.running === key ? h('span', { class: 'working', role: 'status' }, h('i', { 'aria-hidden': 'true' }), 'Working') : null,
      hint),
    h('div', { class: 'terminal-line' },
      explained(h('span', {}, 'The same in a terminal'), 'The command that does what the form above is set to, for the program installed on a computer. It gives the same tables.'),
      line,
      h('button', { type: 'button', class: 'link', onclick: (event) => {
        navigator.clipboard?.writeText(line.textContent);
        const button = event.currentTarget;
        button.textContent = 'Copied';
        setTimeout(() => { button.textContent = 'Copy'; }, 1500);
      } }, 'Copy')));
}

export function drawPlate() {
  // A donor can be excluded from the plate at the step that is open, once it has a result with donors.
  const key = app.current;
  const state = isStep(key) ? app.runs.get(key) : null;
  const here = state?.status === 'done' && resultPath(key) && !['merge', 'haplotypes'].includes(key) ? state : null;
  fill(byId('plate-panel'), plateView({
    model: app.model,
    notes: app.plateNotes,
    ...app.plate,
    excluded: excludedDonors(),
    donorTick: (well) => (here && well.donor
      ? tickFor('donors', well.donor, here.excluded.donors.includes(well.donor), (kind, name, out) => exclude(key, kind, name, out), { label: `Include this donor after “${stepById(key).name}”` })
      : null),
    change: (patch) => {
      Object.assign(app.plate, patch, { animate: false });
      tip.hide();
      const focused = document.activeElement?.getAttribute?.('aria-label');
      drawPlate();
      if (focused) [...byId('plate-panel').querySelectorAll('[aria-label]')].find((element) => element.getAttribute('aria-label') === focused)?.focus();
    },
  }));
}
