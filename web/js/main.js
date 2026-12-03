// The page: the steps on the left, the form of the current step, the
// plate beside it and the results below.

import { FROM_DATABASE, FROM_GENOMES, genomeFiles, genomeLabel, isBuiltIn, isGenome, loadBuiltIn, suggestionFor } from './database.js';
import { latest } from './latest.js';
import { byId, fill, h, rich, tip } from './dom.js';
import { ONE_THREAD, Engine } from './engine.js';
import { explained } from './explain.js';
import { Files, download, groupFiles, kindOf } from './files.js';
import { form, inputField } from './forms.js';
import { Screen } from './log.js';
import { NOTES, NOT_IN_A_BROWSER, STEPS, stepById } from './pipeline.js';
import { PlateModel } from './platemodel.js';
import { plateView } from './plateview.js';
import { messages, preview, summaryOf } from './results.js';
import { cleanName, inputsOf, needsOf, optionsSet, orderOf, resultName } from './series.js';
import { commandLine, commandName, findCommand, roleOf, typed } from './spec.js';
import { readFasta, readTable, sizeOf, textOf } from './tables.js';
import { zipOf } from './zip.js';

const LOG_FILE = 'immunediscover.log';
const COMMANDS = 'commands';
const SEVERAL = 'several';
const EXAMPLE = ['plate.fastq.gz', 'indices.tsv'];
const METRIC_OF_STEP = { demultiplex: 'reads', exact: 'known', alleles: 'new', genotype: 'heterozygous' };
/** The steps whose result the page sums up. */
const SUMMED_UP = new Set([...Object.keys(METRIC_OF_STEP), 'together', 'dgenes', 'genome', 'chimera']);

const app = {
  engine: new Engine({ single: 'bin/immunediscover.wasm', threaded: 'bin/immunediscover-threads.wasm' }),
  spec: null,
  files: new Files(),
  model: new PlateModel(),
  /** key (a step id, or "cmd:" and a command name) -> the state of its form and its last run */
  runs: new Map(),
  current: 'demultiplex',
  running: null,
  plate: { metric: null, plate: 0, selected: null, animate: false },
  tab: 'summary',
  shownFile: null,
  tables: new Map(),
  /** step id -> option name -> { default: …, "-g V": … }: what a step uses for fields left empty */
  usual: new Map(),
  /** the alleles that come with the page: `{ about, files }` (database.js), or `null` */
  builtIn: null,
  /** the name of the plate, put in front of the names of the results */
  name: '',
  /**
   * The run of several steps: the ticked steps, whether it is running, the
   * steps it runs and how far it is, and how the last one ended
   * (`{ kind: 'done' | 'failed' | 'stopped' | 'lacking', step }`).
   */
  series: { chosen: new Set(STEPS.filter((step) => !step.optional).map((step) => step.id)), running: false, order: [], at: 0, outcome: null },
};

// ---------------------------------------------------------------- state

const isStep = (key) => !key.startsWith('cmd:') && key !== COMMANDS && key !== SEVERAL;
/** A view that is no form of a command: the list of commands, the run of several steps. */
const isView = (key) => key === COMMANDS || key === SEVERAL;
const commandOf = (key) => findCommand(app.spec, isStep(key) ? stepById(key).command : key.slice(4));

function stateOf(key) {
  let state = app.runs.get(key);
  if (state) return state;
  const command = commandOf(key);
  const step = isStep(key) ? stepById(key) : null;
  const values = {};
  for (const [long, value] of Object.entries(step?.set ?? {})) {
    values[command.arguments.find((argument) => argument.long === long).id] = value;
  }
  for (const argument of command.arguments) {
    if (roleOf(argument) !== 'result' || argument.kind !== 'positional') continue;
    const ending = /fasta/.test(commandName(command)) ? '.fasta' : '.tsv';
    values[argument.id] = step?.results?.[argument.id] ? resultName(app.name, step.results[argument.id]) : `${command.path.join('-')}${argument.value_name === 'SUMMARY' ? '-summary' : ''}${ending}`;
  }
  // `auto`: the names the page gave the results, to tell them from names typed by hand.
  state = { values, picked: new Set(), status: 'idle', screen: null, produced: [], seconds: null, error: null, wrote: null, auto: Object.fromEntries(Object.keys(step?.results ?? {}).map((id) => [id, values[id]])) };
  app.runs.set(key, state);
  return state;
}

/** The table a step wrote, if it has run. */
function resultPath(stepId) {
  const state = app.runs.get(stepId);
  if (!state || state.status !== 'done') return null;
  // The name it was run with: the form may have been given another since.
  const name = state.wrote ?? state.values[Object.keys(stepById(stepId).results)[0]];
  return [name, `${name}.gz`].find((path) => app.files.has(path)) ?? null;
}

/**
 * Name the plate: the results of the steps get the name in front, where
 * their names were not typed by hand.
 */
function namePlate(text) {
  app.name = cleanName(text);
  for (const step of STEPS) {
    const state = stateOf(step.id);
    for (const [id, base] of Object.entries(step.results)) {
      const next = resultName(app.name, base);
      if (state.values[id] === state.auto[id]) state.values[id] = next;
      state.auto[id] = next;
    }
  }
}

/** Fill the inputs of the steps nobody chose by hand with what fits best. */
function suggestInputs() {
  const files = app.files.visible().sort((a, b) => b.added - a.added);
  for (const step of STEPS) {
    const state = stateOf(step.id);
    for (const [id, input] of Object.entries(step.inputs)) {
      if (state.picked.has(id) && app.files.has(state.values[id])) continue;
      state.picked.delete(id);
      const earlier = (input.from ?? []).map(resultPath).find(Boolean);
      // Among the files that were added (not made by a step), the newest
      // that fits the best pattern; without one, the alleles of the page.
      const fitting = suggestionFor(input, files);
      state.values[id] = earlier ?? fitting?.path ?? undefined;
    }
  }
}

async function table(path) {
  const file = app.files.all.get(path);
  if (!file) return { columns: [], rows: [], complete: true };
  const cached = app.tables.get(path);
  if (cached && cached.added === file.added) return cached.table;
  const read = await readTable(file.blob, { limit: 2_000_000 });
  app.tables.set(path, { added: file.added, table: read });
  return read;
}

/** Gather what the steps wrote into the plate. */
async function rebuildPlate() {
  const model = new PlateModel();
  const sheet = stateOf('demultiplex').values.indices;
  const demultiplexed = resultPath('demultiplex');
  try {
    if (demultiplexed && sheet && app.files.has(sheet)) model.addIndexSheet(await table(sheet));
    if (demultiplexed) {
      const counts = app.runs.get('demultiplex').produced.find((path) => path.endsWith('.log'));
      if (counts) model.addReadCounts(await table(counts));
    }
    if (resultPath('exact')) model.addAlleles('known', await table(resultPath('exact')));
    if (resultPath('alleles')) model.addAlleles('found', await table(resultPath('alleles')));
    if (resultPath('genotype')) {
      // Started at this step with a table of alleles from elsewhere: that
      // table says which donor is in which well, and what it carries.
      const given = stateOf('genotype').values.input;
      if (!resultPath('alleles') && !resultPath('exact') && given && app.files.has(given)) {
        const alleles = await table(given);
        if (alleles.columns.includes('allele_name')) model.addAlleles('found', alleles);
      }
      model.addGenotypes(await table(resultPath('genotype')));
    }
    // A sheet that was chosen but not run here still says which indices
    // the wells of the other tables had.
    if (!demultiplexed && sheet && app.files.has(sheet)) model.addIndices(await table(sheet));
  } catch (error) {
    console.error(error);
  }
  app.model = model;
  if (app.plate.selected && !model.wells.has(app.plate.selected)) app.plate.selected = null;
}

// ---------------------------------------------------------------- running

function errorOf(state, result) {
  if (result.crash === 'stopped') return null;
  const lines = state.screen.plain().split('\n');
  const at = lines.findIndex((line) => /^error\b/i.test(line));
  // The message of the program, without what only helps in a terminal.
  if (at >= 0) {
    return lines.slice(at).filter((line) => !/^For more information, try /.test(line)).join('\n').replace(/^error:\s*/i, '').trim();
  }
  if (result.crash) return `The program stopped unexpectedly (${result.crash}). The messages below show how far it came.`;
  return lines.filter(Boolean).slice(-3).join('\n');
}

async function run(key) {
  if (app.running) return;
  const state = stateOf(key);
  const { args, missing } = commandLine(commandOf(key), state.values);
  if (missing.length > 0) return;
  const writes = isStep(key) ? state.values[Object.keys(stepById(key).results)[0]] : null;
  Object.assign(state, { status: 'running', screen: new Screen(), error: null, produced: [], seconds: null, oneThread: null });
  app.running = key;
  app.tab = 'messages';
  drawAll();

  let due = false;
  const result = await app.engine.run(args, app.files.blobs(), (text) => {
    state.screen.write(text);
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
  for (const path of result.removed) app.files.all.delete(path);
  for (const file of result.files) app.files.all.set(file.path, { blob: file.blob, from: file.path === LOG_FILE ? 'log' : key, added: ++app.files.count });
  if (result.code === 0) {
    state.status = 'done';
    state.wrote = writes;
    state.produced = result.files.map((file) => file.path).filter((path) => path !== LOG_FILE && app.files.visible().some((file) => file.path === path));
    app.shownFile = state.produced.find((path) => !path.endsWith('.log')) ?? state.produced[0] ?? null;
    const summarised = isStep(key) && SUMMED_UP.has(key);
    app.tab = summarised ? 'summary' : state.produced.length > 0 ? 'tables' : 'messages';
    if (key in METRIC_OF_STEP) Object.assign(app.plate, { metric: METRIC_OF_STEP[key], animate: true });
  } else {
    state.status = result.crash === 'stopped' ? 'idle' : 'failed';
    state.error = errorOf(state, result);
    app.tab = 'messages';
  }
  suggestInputs();
  await rebuildPlate();
  drawAll();
  app.plate.animate = false;
}

// ---------------------------------------------------------------- drawing

function drawSteps() {
  const words = { idle: 'not run yet', running: 'running', done: 'done', failed: 'stopped with an error' };
  fill(byId('steps'), STEPS.map((step) => {
    const state = stateOf(step.id);
    const note = state.status === 'done' && state.seconds !== null ? `done in ${state.seconds < 10 ? state.seconds.toFixed(1) : Math.round(state.seconds)} s` : step.optional && state.status === 'idle' ? step.optional : words[state.status];
    return h('li', { class: `step-item ${state.status}` },
      explained(h('button', { type: 'button', 'aria-current': app.current === step.id ? 'step' : null, onclick: () => show(step.id) },
        h('span', { class: 'dot', 'aria-hidden': 'true' }),
        h('span', { class: 'step-name' }, step.name),
        h('span', { class: 'step-note' }, note)), step.summary, `${step.name}: immunediscover ${step.command}`));
  }));
  byId('all-commands').setAttribute('aria-current', String(!isStep(app.current) && app.current !== SEVERAL));
  byId('several').setAttribute('aria-current', String(app.current === SEVERAL));
}

const downloadIcon = () => h('svg', { viewBox: '0 0 16 16', 'aria-hidden': 'true' }, h('path', { d: 'M8 1.5v8.2m0 0L4.6 6.4M8 9.7l3.4-3.3M2.5 12.5V14h11v-1.5' }));

/**
 * Download several files in one go: as a .zip, or one after the other
 * when they are too large for one.
 */
async function downloadAll(name, files, button) {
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

/** What a step or a run of a command is called, and the command behind it. */
const nameOfRun = (from) => (isStep(from) ? stepById(from).name : from.slice(4));
const commandOfRun = (from) => (isStep(from) ? stepById(from).command : from.slice(4));

/** What each group of the list of files holds. */
const GROUP_MEANING = {
  added: 'What you added to the page, and the files of the example. They are read where they are; the page changes none of them.',
  database: 'Alleles the page brings itself. A step uses them when you added no known alleles that fit it.',
  genomes: 'The human genome as UCSC serves it, with its latest patches. The page does not hold it: the step “Locate on the genome” fetches the regions with immunoglobulin genes from it, a megabyte or less.',
  prepared: 'Reads made ready for the analysis: merged pairs, and the table of reads with their well and donor.',
  results: 'The tables every other step and command wrote, step by step.',
  log: 'Every command the page ran, with its messages: what a terminal would have shown.',
};

function drawFiles() {
  const files = app.files.visible();
  const groups = groupFiles(files, { commandOf: commandOfRun, nameOf: nameOfRun });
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
    return h('section', { class: `file-group ${group.id}` },
      h('div', { class: 'file-group-head' },
        explained(h('h3', {}, group.title), GROUP_MEANING[group.id]),
        all.length > 1 && group.id !== 'genomes' ? h('button', { type: 'button', class: 'quiet', title: `Download the ${all.length} files as one .zip`, onclick: (event) => downloadAll(zipNames[group.id], all, event.currentTarget) }, 'All as .zip') : null),
      aboutOf(group),
      group.parts.map((part) => [
        part.title ? h('h4', {}, part.title) : null,
        h('ul', {}, part.files.map(row)),
      ]));
  }));
  byId('files-empty').hidden = files.some((file) => !isBuiltIn(file));
  byId('load-example').hidden = files.some((file) => file.from === 'example');
}

/** The files the last run of a step wrote, each with its download, above the tabs. */
function producedBar(key, state) {
  // The result first, logs last.
  const main = isStep(key) ? resultPath(key) : null;
  const rank = (path) => (path === main ? 0 : path.endsWith('.log') ? 2 : 1);
  const files = state.produced.filter((path) => app.files.has(path)).sort((a, b) => rank(a) - rank(b))
    .map((path) => ({ path, blob: app.files.blob(path) }));
  if (files.length === 0) return null;
  return h('div', { class: 'produced' },
    explained(h('span', { class: 'produced-title' }, files.length === 1 ? 'Written by this run' : `Written by this run: ${files.length} files`), 'The files the last run of this step wrote. They are also listed under Files, on the left.'),
    h('ul', {}, files.map((file) => h('li', {},
      h('button', { type: 'button', class: 'download', title: `Download ${file.path}`, onclick: () => download(file.path, file.blob) },
        downloadIcon(), h('span', {}, file.path), h('small', {}, sizeOf(file.blob.size)))))),
    files.length > 1 ? h('button', { type: 'button', class: 'quiet', onclick: (event) => downloadAll(`immunediscover-${commandOfRun(key).replace(/ /g, '-')}`, files, event.currentTarget) }, 'All as .zip') : null);
}

/** On how many threads long steps run, and why not on more: the note in the header. */
async function drawThreads() {
  const { threads, why } = await app.engine.threadState();
  const note = byId('threads');
  note.textContent = threads > 1 ? `${threads} threads` : '1 thread';
  note.classList.toggle('held-back', threads === 1);
  app.threads = threads > 1
    ? { title: `${threads} threads`, text: `Long work (aligning reads, looking for flanks, merging pairs) is spread over the ${threads} cores of this computer. Reading and writing tables is done by one. The messages of a step say on how many threads it worked.` }
    : { title: 'Long steps run on one core', text: ONE_THREAD[why] };
}

function welcome() {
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

function drawCommandList() {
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

function drawStep() {
  const host = byId('step');
  const key = app.current;
  if (key === COMMANDS) {
    fill(host, drawCommandList());
    return;
  }
  if (key === SEVERAL) {
    fill(host, drawSeveral());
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
    hint.textContent = app.running === key ? '' : busy ? 'Another step is running.' : missing.length > 0
      ? `Still needed: ${missing.map((argument) => step?.inputs?.[argument.id]?.label ?? argument.value_name.toLowerCase()).join(', ')}.` : '';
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
    changed: ({ redraw } = {}) => (redraw ? drawStep() : update()),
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

/** The field for the name of the plate, above the steps. */
function drawPlateName() {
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
      id: 'plate-name-input', type: 'text', placeholder: 'for example plate7', spellcheck: 'false', autocomplete: 'off',
      oninput: (event) => {
        namePlate(event.currentTarget.value);
        say();
        drawStep();
      },
    }),
    note);
}

const statusWords = { idle: 'not run yet', running: 'running', done: 'done', failed: 'stopped with an error' };

/**
 * The run of several steps: which steps, what each needs, and one button
 * that runs them one after the other. Every step is run as its own form
 * is set.
 */
function drawSeveral() {
  const series = app.series;
  const busy = app.running !== null;
  const ticked = orderOf(STEPS, series.chosen);
  const files = app.files.visible().filter((file) => file.from !== 'log').sort((a, b) => a.added - b.added);
  const before = new Set();
  const lackingOf = [];
  const cards = STEPS.map((step) => {
    const on = series.chosen.has(step.id);
    const command = commandOf(step.id);
    const state = stateOf(step.id);
    const box = h('input', {
      type: 'checkbox', id: `several-${step.id}`, checked: on, disabled: series.running,
      onchange: () => {
        if (box.checked) series.chosen.add(step.id);
        else series.chosen.delete(step.id);
        series.outcome = null;
        drawStep();
      },
    });
    let body = null;
    if (on) {
      const inputs = inputsOf(step, command, before);
      // What an earlier step of the run writes is taken from that step,
      // whatever was chosen for it by hand before.
      for (const { argument, from } of inputs) if (from) state.picked.delete(argument.id);
      const { lacking } = needsOf(step, commandLine(command, state.values).missing, before);
      if (lacking.length > 0) lackingOf.push({ step, lacking });
      const options = optionsSet(command, state.values);
      const written = state.values[Object.keys(step.results)[0]];
      body = h('div', { class: 'several-body' },
        inputs.map(({ argument, from }) => (from
          ? h('p', { class: 'several-line' }, h('strong', {}, `${step.inputs[argument.id].label}: `), `what the step “${stepById(from).name}” writes`)
          : inputField(argument, {
            command, step, values: state.values, picked: state.picked, files,
            changed: () => drawStep(),
            addFile: async () => (await chooseFiles())[0] ?? null,
          }))),
        h('p', { class: 'several-line' }, h('strong', {}, 'Options: '),
          options.length > 0 ? h('code', {}, options.join(' ')) : 'as the program sets them',
          ' ', h('button', { type: 'button', class: 'link', disabled: series.running, onclick: () => show(step.id) }, 'Change in the step')),
        h('p', { class: 'several-line' }, h('strong', {}, 'Writes: '), h('code', {}, written)),
        lacking.length > 0 ? h('p', { class: 'several-line lacking' }, `Still needed: ${lacking.map((argument) => step.inputs?.[argument.id]?.label ?? argument.value_name.toLowerCase()).join(', ')}.`) : null);
      before.add(step.id);
    }
    return h('li', { class: `several-step${on ? ' on' : ''}` },
      h('div', { class: 'several-head' },
        h('label', { for: box.id }, box, h('span', { class: 'several-name' }, step.name)),
        h('span', { class: 'several-note' }, on && state.status !== 'idle' ? statusWords[state.status] : step.optional ?? '')),
      h('p', { class: 'several-about' }, step.summary),
      body);
  });

  const outcome = series.outcome;
  const nameOf = (id) => stepById(id).name;
  const banner = !outcome ? null
    : outcome.kind === 'done'
      ? h('div', { class: 'banner note', role: 'status' }, h('strong', {}, series.order.length === 1 ? 'The step is done' : `All ${series.order.length} steps are done`),
        h('p', {}, 'Every step shows its results as when it is run alone. Open one:'),
        h('p', { class: 'several-open' }, series.order.map((id) => h('button', { type: 'button', onclick: () => show(id) }, nameOf(id)))))
      : h('div', { class: outcome.kind === 'stopped' ? 'banner note' : 'banner error', role: outcome.kind === 'stopped' ? 'status' : 'alert' },
        h('strong', {}, outcome.kind === 'stopped' ? `The run was stopped at “${nameOf(outcome.step)}”` : outcome.kind === 'lacking' ? `The run stopped before “${nameOf(outcome.step)}”: the step lacks something it needs` : `The run stopped at “${nameOf(outcome.step)}”: the step ended with an error`),
        h('p', {}, 'The steps before it are done, and the steps after it were not run. ',
          h('button', { type: 'button', class: 'link', onclick: () => show(outcome.step) }, `Open “${nameOf(outcome.step)}”`)));

  const ready = ticked.length > 0 && lackingOf.length === 0;
  const hint = series.running ? ''
    : busy ? 'Another step is running.'
      : ticked.length === 0 ? 'Tick at least one step.'
        : lackingOf.length > 0 ? `Still needed: ${lackingOf.map(({ step, lacking }) => `${lacking.map((argument) => step.inputs?.[argument.id]?.label ?? argument.value_name.toLowerCase()).join(', ')} (${step.name})`).join('; ')}.` : '';
  return h('div', { class: 'several' },
    h('h1', {}, 'Run several steps'),
    h('p', { class: 'lead' }, 'Tick the steps, give each what it needs, and run them one after the other. A step takes what the step before it wrote. Each step is run as its own form is set, and afterwards shows its results as when it is run alone.'),
    banner,
    h('ol', { class: 'several-steps' }, cards),
    h('div', { class: 'run-bar' },
      h('button', { type: 'button', class: 'primary', disabled: busy || !ready, onclick: runSeries }, ticked.length === 1 ? 'Run this step' : `Run these ${ticked.length} steps`),
      series.running ? h('button', { type: 'button', onclick: () => app.engine.stop() }, 'Stop') : null,
      series.running ? h('span', { class: 'working', role: 'status' }, h('i', { 'aria-hidden': 'true' }), `Step ${series.at + 1} of ${series.order.length}: ${nameOf(series.order[series.at])}`) : null,
      h('p', { class: 'run-hint' }, hint)));
}

/** Run the ticked steps one after the other; stop at the first that does not end well. */
async function runSeries() {
  if (app.running || app.series.running) return;
  const series = app.series;
  Object.assign(series, { running: true, order: orderOf(STEPS, series.chosen).map((step) => step.id), at: 0, outcome: null });
  let outcome = null;
  for (const [at, key] of series.order.entries()) {
    series.at = at;
    // The step takes what the steps before it have just written.
    suggestInputs();
    if (commandLine(commandOf(key), stateOf(key).values).missing.length > 0) {
      outcome = { kind: 'lacking', step: key };
      break;
    }
    // Show the step that runs, unless the reader has gone to look at something else.
    if (app.current === SEVERAL || series.order.includes(app.current)) app.current = key;
    await run(key);
    const { status } = stateOf(key);
    if (status !== 'done') {
      outcome = { kind: status === 'failed' ? 'failed' : 'stopped', step: key };
      break;
    }
  }
  Object.assign(series, { running: false, outcome: outcome ?? { kind: 'done' } });
  // Back to the list of the run, with how it ended.
  if (series.order.includes(app.current)) app.current = SEVERAL;
  drawAll();
}

function drawPlate() {
  fill(byId('plate-panel'), plateView({
    model: app.model,
    ...app.plate,
    change: (patch) => {
      Object.assign(app.plate, patch, { animate: false });
      tip.hide();
      const focused = document.activeElement?.getAttribute?.('aria-label');
      drawPlate();
      if (focused) [...byId('plate-panel').querySelectorAll('[aria-label]')].find((element) => element.getAttribute('aria-label') === focused)?.focus();
    },
  }));
}

function drawMessages(state) {
  const host = byId('tab-body');
  if (!host) return;
  const old = host.querySelector('.messages');
  const atEnd = !old || old.scrollTop + old.clientHeight >= old.scrollHeight - 24;
  const drawn = messages(state.screen);
  fill(host, drawn);
  if (atEnd) drawn.scrollTop = drawn.scrollHeight;
}

const TAB_MEANING = {
  summary: 'Figures and charts made from the tables this run wrote.',
  tables: 'The files this run wrote, to look at and to download.',
  messages: 'What the program said while it ran, as a terminal would show it: counts, warnings and how long each stretch took.',
};

async function drawResults() {
  const host = byId('results');
  const key = app.current;
  if (isView(key)) {
    fill(host);
    return;
  }
  const state = stateOf(key);
  if (!state.screen) {
    fill(host, app.shownFile && app.tab === 'tables' ? await fileView() : h('p', { class: 'empty' }, 'Results appear here when the step has run: a summary, the tables it wrote and the messages of the program.'));
    return;
  }
  const tabs = [
    isStep(key) && SUMMED_UP.has(key) && state.status === 'done' ? ['summary', 'Summary'] : null,
    state.produced.length > 0 || (app.shownFile && app.tab === 'tables') ? ['tables', 'Tables'] : null,
    ['messages', 'Messages'],
  ].filter(Boolean);
  if (!tabs.some(([id]) => id === app.tab)) app.tab = tabs[0][0];
  const body = h('div', { id: 'tab-body', class: 'tab-body', role: 'tabpanel' });
  fill(host,
    state.status === 'failed' ? h('div', { class: 'banner error', role: 'alert' }, h('strong', {}, 'The step stopped with an error'), h('pre', {}, state.error)) : null,
    state.oneThread ? h('div', { class: 'banner note' }, h('strong', {}, 'This run worked on one thread'), h('p', {}, rich(ONE_THREAD[state.oneThread]))) : null,
    state.status === 'done' ? producedBar(key, state) : null,
    h('div', { class: 'tabs', role: 'tablist' }, tabs.map(([id, label]) =>
      explained(h('button', { type: 'button', role: 'tab', 'aria-selected': String(app.tab === id), onclick: () => { app.tab = id; drawResults(); } }, label), TAB_MEANING[id]))),
    body);
  if (app.tab === 'messages') drawMessages(state);
  else if (app.tab === 'tables') fill(body, await fileView(state.produced));
  else {
    const summary = await summaryOf(key, {
      model: app.model, resultPath, table,
      values: stateOf(key).values,
      // The known alleles the step was run with, to lay new sequences beside.
      database: async () => {
        const path = stateOf(key).values.fasta;
        const file = path && app.files.all.get(path);
        return file ? readFasta(file.blob).catch(() => null) : null;
      },
    });
    if (byId('tab-body') === body) fill(body, summary ?? h('p', { class: 'empty' }, 'Nothing to summarise.'));
  }
}

/** A file shown as a table or as text, with the files of the step to choose from. */
async function fileView(paths = []) {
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

function drawAll() {
  drawSteps();
  drawFiles();
  drawStep();
  drawPlate();
  drawResults();
}

function show(key) {
  app.current = key;
  const state = isView(key) ? null : stateOf(key);
  app.tab = state?.status === 'done' ? (isStep(key) && SUMMED_UP.has(key) ? 'summary' : 'tables') : 'messages';
  if (state?.produced.length) app.shownFile = state.produced.find((path) => !path.endsWith('.log')) ?? state.produced[0];
  if (state?.status === 'done' && METRIC_OF_STEP[key]) app.plate.metric = METRIC_OF_STEP[key];
  drawAll();
  byId('work').focus({ preventScroll: true });
}

function showFile(path) {
  app.shownFile = path;
  app.tab = 'tables';
  drawResults().then(() => byId('results').scrollIntoView({ behavior: 'smooth', block: 'start' }));
}

// ---------------------------------------------------------------- files

function addFiles(list, from = 'you') {
  const paths = [];
  for (const file of list) {
    app.files.all.set(file.name, { blob: file, from, added: ++app.files.count });
    paths.push(file.name);
  }
  if (paths.length > 0) app.files.changed();
  return paths;
}

/** Ask for files from this computer; resolves with their names. */
function chooseFiles() {
  const input = byId('file-input');
  return new Promise((resolve) => {
    input.value = '';
    input.onchange = () => resolve(addFiles(input.files));
    input.oncancel = () => resolve([]);
    input.click();
  });
}

async function loadExample() {
  const button = byId('load-example');
  button.disabled = true;
  try {
    const files = await Promise.all(EXAMPLE.map(async (name) => {
      const answer = await latest(`example/${name}`);
      if (!answer.ok) throw new Error(`example/${name}: ${answer.status}`);
      return new File([await answer.blob()], name);
    }));
    addFiles(files, 'example');
  } finally {
    button.disabled = false;
  }
}

function watchDrops() {
  const veil = byId('drop-veil');
  let depth = 0;
  const withFiles = (event) => [...(event.dataTransfer?.types ?? [])].includes('Files');
  window.addEventListener('dragenter', (event) => {
    if (!withFiles(event)) return;
    depth += 1;
    veil.hidden = false;
  });
  window.addEventListener('dragleave', (event) => {
    if (!withFiles(event)) return;
    depth = Math.max(0, depth - 1);
    if (depth === 0) veil.hidden = true;
  });
  window.addEventListener('dragover', (event) => {
    if (withFiles(event)) event.preventDefault();
  });
  window.addEventListener('drop', (event) => {
    if (!withFiles(event)) return;
    event.preventDefault();
    depth = 0;
    veil.hidden = true;
    addFiles(event.dataTransfer.files);
  });
}

// ---------------------------------------------------------------- start

/** Ask the program what its steps use when a field is left empty. */
async function learnUsualValues() {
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

async function start() {
  try {
    app.spec = await app.engine.describe();
  } catch (error) {
    byId('starting').classList.add('failed');
    byId('starting-text').textContent = `The program could not be loaded: ${error.message}. Reload the page; if that does not help, the browser may be too old to run it.`;
    return;
  }
  byId('version').textContent = app.spec.version;
  await drawThreads();
  tip.on(byId('threads'), () => [h('strong', {}, app.threads.title), h('span', {}, rich(app.threads.text))]);
  explained(byId('local'), 'The program itself was loaded into this page and runs on your computer. Files you add are opened by your browser and are not sent to a server. Closing the tab lets go of them, so download what you want to keep.');
  await learnUsualValues();
  app.files.addEventListener('change', async () => {
    suggestInputs();
    await rebuildPlate();
    drawAll();
  });
  byId('add-files').addEventListener('click', () => chooseFiles());
  byId('load-example').addEventListener('click', loadExample);
  byId('all-commands').addEventListener('click', () => show(COMMANDS));
  byId('several').addEventListener('click', () => show(SEVERAL));
  drawPlateName();
  window.matchMedia('(prefers-color-scheme: dark)').addEventListener('change', drawPlate);
  document.addEventListener('keydown', (event) => {
    if (event.key === 'Escape' && app.plate.selected) {
      app.plate.selected = null;
      drawPlate();
    }
  });
  watchDrops();
  // The alleles that come with the page, for the steps that are given none.
  app.builtIn = await loadBuiltIn(latest);
  for (const { path, blob } of app.builtIn?.files ?? []) app.files.all.set(path, { blob, from: FROM_DATABASE, added: ++app.files.count });
  for (const { path, blob } of genomeFiles()) app.files.all.set(path, { blob, from: FROM_GENOMES, added: ++app.files.count });
  suggestInputs();
  byId('starting').hidden = true;
  byId('app').hidden = false;
  drawAll();
}

// For the tests in a browser: what the page knows.
window.immunediscover = app;
start();
