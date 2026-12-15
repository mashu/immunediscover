// The page: the steps on the left, the form of the current step, the
// plate beside it and the results below.

import { FROM_DATABASE, FROM_GENOMES, genomeFiles, genomeLabel, isBuiltIn, isGenome, loadBuiltIn, suggestionFor } from './database.js';
import { latest } from './latest.js';
import { byId, fill, h, rich, tip } from './dom.js';
import { ONE_THREAD, Engine } from './engine.js';
import { behind, commandFor, countOf, donorsOfPlate, isNothing, listOf, nothing, tablesFor, withName, withNames } from './excluded.js';
import { excludedView, tickFor } from './excludedview.js';
import { explained } from './explain.js';
import { knownAlleles } from './fasta.js';
import { Files, MANY_FILES, download, findFiles, foldKey, groupFiles, isUnfolded, kindOf } from './files.js';
import { form } from './forms.js';
import { ChangedElsewhere, Kept, LARGEST_SERVED, filesToKeep, isCopied, isSent, newId, ofAnalysis, rememberAnalysis, rememberedAnalysis, servedFolder, storedFolder, whyNotKept } from './kept.js';
import { Screen } from './log.js';
import { NOTES, NOT_IN_A_BROWSER, STEPS, stepById, stepCommandOf, stepNameOf } from './pipeline.js';
import { PlateModel, plateFrom } from './platemodel.js';
import { regionsRead } from './regions.js';
import { plateView } from './plateview.js';
import { messages, preview, summaryOf } from './results.js';
import { BESIDE, LOG_FILE, writtenBeside, changesOf, errorSaid, producedBy, shownFirst, writtenAs } from './runs.js';
import { cleanName, lastDone, needsOf, orderOf, resultName, stepToBegin, takenFrom } from './series.js';
import { commandLine, commandName, findCommand, roleOf, typed } from './spec.js';
import { notRead, readTable, rowsIn, sizeOf } from './tables.js';
import { TOO_FEW, shareThrough } from './merge.js';
import { zipOf } from './zip.js';

const COMMANDS = 'commands';
const EXAMPLE = ['plate.fastq.gz', 'indices.tsv'];
const METRIC_OF_STEP = { demultiplex: 'reads', exact: 'known', alleles: 'new', genotype: 'heterozygous' };
/** The steps whose result the page sums up. */
const SUMMED_UP = new Set([...Object.keys(METRIC_OF_STEP), 'merge', 'haplotypes', 'dgenes', 'genome', 'chimera']);

const app = {
  engine: new Engine({ single: 'bin/immunediscover.wasm', threaded: 'bin/immunediscover-threads.wasm' }),
  spec: null,
  files: new Files(),
  model: new PlateModel(),
  /** what the plate could not show of the files it was gathered from, as sentences (`plateFrom`) */
  plateNotes: [],
  /** key (a step id, or "cmd:" and a command name) -> the state of its form and its last run */
  runs: new Map(),
  current: STEPS[0].id,
  /** whether the step on the page was chosen by hand: until then the page shows the step the files are for */
  chose: false,
  running: null,
  plate: { metric: null, plate: 0, selected: null, log: false, animate: false },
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
   * The steps that are ticked to be run one after the other, whether such
   * a run is going on, the steps it runs and how far it is, and how the
   * last one ended (`{ kind: 'done' | 'failed' | 'stopped' | 'lacking', step }`).
   */
  series: { chosen: new Set(), running: false, order: [], at: 0, outcome: null },
  /** the analyses kept on this computer (kept.js), or null where the browser cannot keep any */
  kept: null,
  /** the groups of files that were folded or unfolded by hand: key (files.js) -> unfolded */
  folds: new Map(),
  /** the folder of the server of this page that the analyses are kept in, as it is shown; null when the browser keeps them */
  keptIn: null,
  /** why the analysis could not be kept the last time, or null */
  notKept: null,
  /** `'changed'` or `'deleted'` when it was not kept because another tab or browser changed or deleted it since (kept.js `ChangedElsewhere`), else null */
  changedElsewhere: null,
  /** why the kept analyses could not be listed or one could not be opened, or null */
  unopened: null,
  /**
   * the analysis on the page once it is kept: `{ id, created, missing }`;
   * `missing` are its files that the page does not hold, as kept.js
   * `open` gives them: they stay part of the analysis
   */
  analysis: null,
  /** the other analyses that are kept, for the list to open one from */
  others: [],
  /** whether an analysis is being opened or written at the moment */
  opening: false,
  keeping: false,
  /** the step whose rows the program is sorting by what is excluded, or null */
  excluding: null,
  /** the text typed to find a donor or an allele by its name in the tab "Excluded" */
  find: { donors: '', alleles: '' },
};

// ---------------------------------------------------------------- state

const isStep = (key) => !key.startsWith('cmd:') && key !== COMMANDS;
const commandOf = (key) => findCommand(app.spec, isStep(key) ? stepById(key).command : key.slice(4));

function stateOf(key) {
  let state = app.runs.get(key);
  // A kept analysis can hold a step the page no longer has: it has no command to ask.
  const step = isStep(key) ? stepById(key) ?? null : null;
  if (state) {
    // A step of an analysis kept before the page set a value has it now.
    for (const [long, value] of Object.entries(step?.set ?? {})) {
      const id = commandOf(key)?.arguments.find((argument) => argument.long === long)?.id;
      if (id && !(id in state.values)) state.values[id] = value;
    }
    return state;
  }
  const command = commandOf(key);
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
  state = {
    values, picked: new Set(), status: 'idle', screen: null, produced: [], seconds: null, error: null, wrote: null, auto: Object.fromEntries(Object.keys(step?.results ?? {}).map((id) => [id, values[id]])),
    // The donors and alleles left out of what the step passes on, what the
    // program said when it last sorted the rows, and what the step read when it ran.
    excluded: nothing(), sorted: null, read: null,
  };
  app.runs.set(key, state);
  return state;
}

/** The table a step wrote, if it has run. */
function resultPath(stepId) {
  const state = app.runs.get(stepId);
  if (!state || state.status !== 'done') return null;
  // The name it was run with: the form may have been given another since.
  const name = state.wrote ?? state.values[Object.keys(stepById(stepId).results)[0]];
  return writtenAs(name, (path) => app.files.has(path));
}

/** A table a step wrote beside its result (`BESIDE`), or null. */
function besidePath(stepId, ending) {
  const state = app.runs.get(stepId);
  return state ? writtenBeside(state.produced.filter((path) => app.files.has(path)), ending, resultPath(stepId)) : null;
}

/**
 * The table a step passes on to the steps after it: its result, or,
 * when donors or alleles are excluded there, the result without them.
 */
function passedOn(stepId) {
  const result = resultPath(stepId);
  if (!result || isNothing(app.runs.get(stepId).excluded)) return result;
  const { includedFile } = tablesFor(result);
  return app.files.has(includedFile) ? includedFile : result;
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
    // The genes the step is set to work on decide which known alleles fit.
    const gene = state.values[commandOf(step.id).arguments.find((argument) => argument.long === 'gene')?.id];
    for (const [id, given] of Object.entries(step.inputs)) {
      if (state.picked.has(id) && app.files.has(state.values[id])) continue;
      // "None", chosen by hand for an input the command can do without, stays.
      const required = commandOf(step.id).arguments.find((argument) => argument.id === id)?.required;
      if (state.picked.has(id) && state.values[id] === undefined && !required) continue;
      state.picked.delete(id);
      const input = given.byGene ? given.byGene(gene) : given;
      const earlier = (input.from ?? []).map(passedOn).find(Boolean);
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

/** Gather what the steps wrote into the plate (`plateFrom`). */
async function rebuildPlate() {
  const has = (path) => app.files.has(path);
  const notes = [];
  // A table that cannot be read is left out of the plate, and the plate says so.
  const read = async (path) => {
    try {
      return path ? await table(path) : null;
    } catch (error) {
      notes.push(`The table ${path} ${notRead(error)}, and is not shown on the plate.`);
      return null;
    }
  };
  const chosen = stateOf('demultiplex').values.indices;
  const sheet = chosen && has(chosen) ? { name: chosen, blob: app.files.blob(chosen) } : null;
  const demultiplexed = resultPath('demultiplex');
  const parts = {};
  if (demultiplexed) {
    parts.wells = await read(besidePath('demultiplex', BESIDE.wells));
    parts.sheet = sheet;
  } else {
    // A sheet that was chosen but not run here still says which indices
    // the wells of the other tables had.
    parts.indices = sheet;
  }
  if (resultPath('exact')) {
    parts.known = await read(resultPath('exact'));
    // What the marks of possible spill-over rest on, written beside the result.
    parts.rests = await read(writtenAs(stateOf('exact').values.spill_output, has));
  }
  if (resultPath('alleles')) parts.found = await read(resultPath('alleles'));
  if (resultPath('genotype')) {
    // Started at this step with a table of alleles from elsewhere: that
    // table says which donor is in which well, and what it carries.
    const given = stateOf('genotype').values.input;
    if (!resultPath('alleles') && !resultPath('exact') && given && has(given)) {
      const alleles = await read(given);
      if (alleles?.columns.includes('allele_name')) parts.found = alleles;
    }
    parts.genotypes = await read(resultPath('genotype'));
  }
  const plate = await plateFrom(parts);
  app.model = plate.model;
  app.plateNotes = [...notes, ...plate.notes];
  if (app.plate.selected && !app.model.wells.has(app.plate.selected)) app.plate.selected = null;
}

// ---------------------------------------------------------------- excluded

const sleep = (milliseconds) => new Promise((resolve) => setTimeout(resolve, milliseconds));

/** Ask the program something on the side, as soon as it is free. */
async function quietly(args, files, onText = () => {}) {
  for (;;) {
    while (app.engine.running) await sleep(40);
    try {
      return await app.engine.run(args, files, onText, { quick: true });
    } catch (error) {
      // Another question got in first.
      if (!/already running/.test(error.message)) throw error;
    }
  }
}

/**
 * Have the program sort the rows of a step's result: those that are
 * passed on, and those of the donors and alleles excluded there. Does
 * nothing when they are sorted already; resolves to whether files changed.
 */
async function sortExcludedOf(key) {
  const state = app.runs.get(key);
  const result = state ? resultPath(key) : null;
  if (!result) return false;
  const choice = state.excluded;
  const before = state.sorted?.files ?? [];
  if (isNothing(choice)) {
    if (!state.sorted) return false;
    for (const path of before) app.files.all.delete(path);
    state.sorted = null;
    return true;
  }
  const stamp = JSON.stringify([result, app.files.all.get(result).added, choice.donors, choice.alleles]);
  if (state.sorted?.stamp === stamp && (state.sorted.error || app.files.has(tablesFor(result).includedFile))) return false;
  app.excluding = key;
  if (app.current === key && app.tab === 'excluded') drawResults();
  const screen = new Screen();
  let done;
  try {
    done = await quietly(commandFor(result, choice), new Map([[result, app.files.blob(result)]]), (text) => screen.write(text));
  } catch (error) {
    done = { code: null, crash: error.message, files: [] };
  }
  app.excluding = null;
  for (const path of before) app.files.all.delete(path);
  if (done.code === 0) {
    // The run was given the result alone and no log: what it wrote are the two tables and what belongs to them.
    const written = changesOf(done).written.filter((file) => file.path !== LOG_FILE);
    for (const file of written) app.files.all.set(file.path, { blob: file.blob, from: key, added: ++app.files.count });
    // How many rows went where is counted in the tables themselves.
    const { includedFile, excludedFile } = tablesFor(result);
    const rowsOf = async (path) => (app.files.has(path) ? rowsIn(app.files.blob(path)) : 0);
    const [out, included] = [await rowsOf(excludedFile), await rowsOf(includedFile)];
    state.sorted = { stamp, files: written.map((file) => file.path), out, included, rows: out + included };
  } else {
    const lines = screen.plain().split('\n').filter(Boolean);
    state.sorted = { stamp, files: [], error: errorSaid(screen.plain())?.split('\n')[0] ?? done.crash ?? lines.at(-1) ?? 'The rows could not be sorted.' };
  }
  return true;
}

let sorting = Promise.resolve(false);

/** Sort the rows of every step by what is excluded there, one step after the other. Resolves to whether files changed. */
function sortExcluded() {
  sorting = sorting.then(async () => {
    let changed = false;
    for (const step of STEPS) changed = (await sortExcludedOf(step.id)) || changed;
    return changed;
  });
  return sorting;
}

/** A file as a step read it: its name and when it came to the page. The files of the page itself come anew with every visit. */
const stampOf = (path) => {
  const file = path ? app.files.all.get(path) : null;
  return file ? (isBuiltIn(file) ? path : `${path}#${file.added}`) : '';
};

/** What a step reads now, by its inputs. */
const readNow = (stepId) => Object.fromEntries(Object.keys(stepById(stepId).inputs).map((id) => [id, stampOf(stateOf(stepId).values[id])]));

/** The steps that were run before what they read changed (excluded.js). */
function lateSteps() {
  return behind(STEPS.map((step) => {
    const state = app.runs.get(step.id);
    const from = Object.entries(step.inputs).flatMap(([id, input]) => (input.from ?? []).filter((other) => state?.values[id] && passedOn(other) === state.values[id]));
    return { id: step.id, done: state?.status === 'done', read: state?.read, reads: state ? readNow(step.id) : {}, from };
  }));
}

/** The steps at which each donor is excluded: donor -> the names of the steps. */
function excludedDonors() {
  const steps = new Map();
  for (const step of STEPS) {
    for (const donor of app.runs.get(step.id)?.excluded.donors ?? []) steps.set(donor, [...(steps.get(donor) ?? []), step.name]);
  }
  return steps;
}

let sortTimer = null;

/** After a change of what is excluded: show it at once, and have the rows sorted shortly. */
function excludedChanged() {
  drawSteps();
  drawPlate();
  drawExcluded();
  keepSoon();
  clearTimeout(sortTimer);
  sortTimer = setTimeout(async () => {
    // A step that is running sorts them when it has finished.
    if (app.running) return;
    const changed = await sortExcluded();
    suggestInputs();
    drawSteps();
    if (changed) {
      drawFiles();
      drawStep();
    }
    drawExcluded();
    keepSoon();
  }, 450);
}

/**
 * Draw what the results show of what is excluded: the count on the tab
 * and, when it is open, the tab itself. A summary stays as it is: its
 * ticks are set, and what was opened in it stays open.
 */
function drawExcluded() {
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

/** Exclude a donor or an allele from what a step passes on (`out`), or bring it back. */
function exclude(key, kind, name, out) {
  const state = stateOf(key);
  state.excluded = withName(state.excluded, kind, name, out);
  excludedChanged();
}

/** Exclude several donors or alleles at once, or bring them all back. */
function excludeAll(key, kind, names, out) {
  const state = stateOf(key);
  state.excluded = withNames(state.excluded, kind, names, out);
  excludedChanged();
}

/**
 * A step that passes reads on and let fewer than half of them through:
 * `{ share, what }`, or null. The step is then shown as failed, although
 * it ran: what it wrote is too little to go on with unseen. The counts
 * are those the program wrote beside the result.
 */
async function tooFewOf(key) {
  const shareOf = async (ending, kept, count) => {
    const path = besidePath(key, ending);
    return path ? shareThrough(await table(path), kept, count) : null;
  };
  const [share, what] = key === 'merge' ? [await shareOf(BESIDE.pairs, 'merged', 'pairs'), 'of the read pairs were merged']
    : key === 'demultiplex' ? [await shareOf(BESIDE.outcomes, 'given to a donor', 'reads'), 'of the reads were given to a donor']
      : [null, null];
  return share !== null && share < TOO_FEW ? { share, what } : null;
}

/** "12 %" for a share between 0 and 1. */
const percentOf = (share) => `${(100 * share).toFixed(share >= 0.0995 ? 0 : 1)} %`;

/** The donors and alleles of a step's result to choose from, or null when it has neither. */
async function excludableOf(key) {
  const state = app.runs.get(key);
  const result = state?.status === 'done' ? resultPath(key) : null;
  if (!result) return null;
  // The table of reads is too large to go through: the plate knows its donors.
  const list = key === 'demultiplex' ? { donors: donorsOfPlate(app.model), alleles: [], reads: true } : listOf(await table(result));
  // Where the table does not say them, the plate knows the wells of a donor, and it knows their reads.
  for (const donor of list.donors) {
    if (donor.wells.length === 0) donor.wells = app.model.wellsOf(donor.name).map((well) => well.well);
    const reads = donor.wells.map((well) => app.model.wells.get(well)?.reads ?? null).filter((count) => count !== null);
    if (!list.reads && reads.length > 0) donor.reads = reads.reduce((sum, count) => sum + count, 0);
  }
  return list.donors.length + list.alleles.length + countOf(state.excluded) > 0 ? list : null;
}

/** The tab "Excluded" of a step. */
function excludedPanel(key, state, list) {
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

// ---------------------------------------------------------------- running

function errorOf(state, result) {
  if (result.crash === 'stopped') return null;
  // The message of the program, where it wrote one.
  const said = errorSaid(state.screen.plain());
  if (said !== null) return said;
  if (result.crash) return `The program stopped unexpectedly (${result.crash}). The messages below show how far it came.`;
  return state.screen.plain().split('\n').filter(Boolean).slice(-3).join('\n');
}

async function run(key) {
  if (app.running || app.starting) return;
  const state = stateOf(key);
  if (isStep(key)) {
    // What is excluded at the steps before is sorted out first: the step
    // reads their tables without it.
    app.starting = true;
    clearTimeout(sortTimer);
    await sortExcluded();
    app.starting = false;
    suggestInputs();
  }
  const { args, missing } = commandLine(commandOf(key), state.values);
  if (missing.length > 0) return;
  if (isStep(key)) state.read = readNow(key);
  const writes = isStep(key) ? state.values[Object.keys(stepById(key).results)[0]] : null;
  const took = state.status === 'done' ? state.seconds : null;
  Object.assign(state, { status: 'running', screen: new Screen(), said: '', error: null, produced: [], seconds: null, oneThread: null, tooFew: null });
  app.running = key;
  app.tab = 'messages';
  drawAll();

  let due = false;
  const result = await app.engine.run(args, app.files.blobs(), (text) => {
    state.screen.write(text);
    state.said += text;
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
  // What the run leaves: all it wrote when it succeeded, its lines in the log otherwise.
  const changes = changesOf(result);
  for (const path of changes.removed) app.files.all.delete(path);
  // A file of the analysis that the page did not hold and that the run removed is no longer part of it.
  if (app.analysis) app.analysis.missing = app.analysis.missing.filter((file) => !changes.removed.includes(file.path));
  for (const file of changes.written) app.files.all.set(file.path, { blob: file.blob, from: file.path === LOG_FILE ? 'log' : key, added: ++app.files.count });
  if (result.code === 0) {
    state.status = 'done';
    state.wrote = writes;
    const listed = new Set(app.files.visible().map((file) => file.path));
    const shown = (path) => path !== LOG_FILE && listed.has(path);
    // A step whose result was already there computes nothing: what it
    // wrote before is still what it wrote.
    const { computed, produced } = producedBy({
      wrote: changes.written.map((file) => file.path).filter(shown),
      result: writtenAs(writes, shown),
      own: app.files.visible().filter((file) => file.from === key && shown(file.path) && !(state.sorted?.files ?? []).includes(file.path)).sort((a, b) => a.added - b.added).map((file) => file.path),
    });
    state.produced = produced;
    // The time of the run that computed the result stays with the step.
    if (!computed && took !== null) state.seconds = took;
    app.shownFile = shownFirst(produced, isStep(key) ? resultPath(key) : null);
    const summarised = isStep(key) && SUMMED_UP.has(key);
    app.tab = summarised ? 'summary' : state.produced.length > 0 ? 'tables' : 'messages';
    if (key in METRIC_OF_STEP) Object.assign(app.plate, { metric: METRIC_OF_STEP[key], animate: true });
    state.tooFew = await tooFewOf(key);
  } else {
    state.tooFew = null;
    state.status = result.crash === 'stopped' ? 'idle' : 'failed';
    state.error = errorOf(state, result);
    app.tab = 'messages';
  }
  // The new result is sorted by what is excluded at this step.
  if (isStep(key)) await sortExcluded();
  suggestInputs();
  await rebuildPlate();
  drawAll();
  app.plate.animate = false;
}

// ---------------------------------------------------------------- drawing

function drawSteps() {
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
const nameOfRun = (from) => (isStep(from) ? stepNameOf(from) : from.slice(4));
const commandOfRun = (from) => (isStep(from) ? stepCommandOf(from) : from.slice(4));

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

/** The files the last run of a step wrote, each with its download, above the tabs. */
function producedBar(key, state) {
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

/** What every ticked step still lacks that no ticked step before it writes. */
function lackingOfTicked() {
  const before = new Set();
  const lacking = [];
  for (const step of orderOf(STEPS, app.series.chosen)) {
    const needs = needsOf(step, commandLine(commandOf(step.id), stateOf(step.id).values).missing, before);
    if (needs.lacking.length > 0) lacking.push({ step, lacking: needs.lacking });
    before.add(step.id);
  }
  return lacking;
}

/** The name of the ticked step that writes what `argument` of the step `key` reads, if there is one. */
function writtenBy(key, argument) {
  const series = app.series;
  if (!isStep(key) || !series.chosen.has(key)) return null;
  const order = orderOf(STEPS, series.chosen).map((step) => step.id);
  const from = takenFrom(stepById(key), argument, new Set(order.slice(0, order.indexOf(key))));
  return from ? stepById(from).name : null;
}

/**
 * Under the list of steps: the button that runs the ticked steps one
 * after the other, what they still need, and how the last such run went.
 * Without a tick there is only a line that says what the ticks are for.
 */
function drawRunTicked() {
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

/** Run the ticked steps one after the other; stop at the first that does not end well. */
async function runSeries() {
  if (app.running || app.series.running) return;
  const series = app.series;
  Object.assign(series, { running: true, order: orderOf(STEPS, series.chosen).map((step) => step.id), at: 0, outcome: null });
  // What an earlier ticked step writes is taken from that step, whatever
  // was chosen for it by hand before.
  const before = new Set();
  for (const key of series.order) {
    const step = stepById(key);
    for (const argument of commandOf(key).arguments) if (takenFrom(step, argument, before)) stateOf(key).picked.delete(argument.id);
    before.add(key);
  }
  let outcome = null;
  // The page shows the step that runs, as long as the reader stays with the run.
  let shown = null;
  for (const [at, key] of series.order.entries()) {
    series.at = at;
    // The step takes what the steps before it have just written.
    suggestInputs();
    if (commandLine(commandOf(key), stateOf(key).values).missing.length > 0) {
      outcome = { kind: 'lacking', step: key };
      if (app.current === shown) app.current = key;
      break;
    }
    if (shown === null || app.current === shown) app.current = key;
    shown = key;
    await run(key);
    const { status, tooFew } = stateOf(key);
    if (status !== 'done') {
      outcome = { kind: status === 'failed' ? 'failed' : 'stopped', step: key };
      break;
    }
    // A step that let too few reads through stops the row: the next steps would work on a remnant.
    if (tooFew) {
      outcome = { kind: 'few', step: key, said: `only ${percentOf(tooFew.share)} ${tooFew.what}` };
      break;
    }
  }
  Object.assign(series, { running: false, outcome: outcome ?? { kind: 'done' } });
  drawAll();
}

function drawPlate() {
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
  excluded: 'Donors and alleles left out of the steps that follow this one.',
  messages: 'What the program said while it ran, as a terminal would show it: counts, warnings and how long each stretch took.',
};

async function drawResults() {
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

/** Kept per FASTA file: the regions of its alleles, as the program wrote them. */
const regionsOfFile = new WeakMap();

/**
 * The framework and complementarity-determining regions of the alleles of
 * a FASTA file, from the table `fasta regions` writes for it. `null` when
 * the file is not there or the program is busy with a step.
 */
async function regionsOfAlleles(path) {
  const file = path && app.files.all.get(path);
  if (!file) return null;
  if (regionsOfFile.has(file.blob)) return regionsOfFile.get(file.blob);
  if (app.running) return null;
  try {
    const result = await quietly(['fasta', 'regions', path, 'regions.tsv', '--no-log'], new Map([[path, file.blob]]));
    const written = result.code === 0 ? result.files.find((entry) => entry.path === 'regions.tsv') : null;
    if (!written) return null;
    const read = regionsRead(await readTable(written.blob));
    regionsOfFile.set(file.blob, read);
    return read;
  } catch {
    return null;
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
  drawAnalysis();
  drawSteps();
  drawFiles();
  drawStep();
  drawPlate();
  drawResults();
  keepSoon();
}

// ------------------------------------------------- analyses that are kept

/** The files of the page that are its own: they come with it and belong to no analysis. */
const OWN_OF_PAGE = [FROM_DATABASE, FROM_GENOMES];
/** Where files come from that somebody added: these are not copied when they are large. */
const ADDED_BY_HAND = ['you', 'example'];

/**
 * What of the page makes an analysis: its files, and what was set and
 * run. The work files of the program are not kept (kept.js).
 */
function analysisNow() {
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

let keepTimer = null;

/** Keep the analysis shortly: after the last of several changes, not after each. */
function keepSoon() {
  if (!app.kept || app.opening || app.running) return;
  clearTimeout(keepTimer);
  keepTimer = setTimeout(keepNow, 400);
}

/**
 * Write the analysis of the page where analyses are kept. An empty page
 * is none. What the page does not hold of it stays part of it.
 */
async function keepNow() {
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
async function keepAsNew() {
  if (!app.kept || app.running || !app.analysis) return;
  app.analysis = { id: newId(), created: Date.now(), missing: app.analysis.missing.filter((file) => !file.copied) };
  Object.assign(app, { notKept: null, changedElsewhere: null });
  await keepNow();
  await listOthers();
  drawAnalysis();
}

/** Take everything of an analysis off the page: what the page brings stays. */
function clearAnalysis() {
  app.runs.clear();
  for (const [path, file] of [...app.files.all]) if (ofAnalysis(file, OWN_OF_PAGE)) app.files.all.delete(path);
  app.tables.clear();
  app.model = new PlateModel();
  Object.assign(app, { name: '', current: STEPS[0].id, chose: false, tab: 'summary', shownFile: null, analysis: null, notKept: null, changedElsewhere: null });
  app.series = { chosen: new Set(), running: false, order: [], at: 0, outcome: null };
  Object.assign(app.plate, { metric: null, plate: 0, selected: null, log: false });
}

/** The other analyses that are kept, the one worked on last first. */
async function listOthers() {
  app.unopened = null;
  try {
    app.others = app.kept ? (await app.kept.list()).filter((entry) => entry.id !== app.analysis?.id) : [];
  } catch (error) {
    app.others = [];
    app.unopened = `The kept analyses could not be listed: ${error?.message || error}.`;
  }
}

/** Begin a new analysis: the one on the page is kept first. */
async function newAnalysis() {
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
async function openAnalysis(id) {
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
async function deleteAnalysis() {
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

const dayOf = (time) => new Date(time).toLocaleDateString(undefined, { year: 'numeric', month: 'short', day: 'numeric' });

/** What an analysis is called in the list: the name of its plate, or the day it was begun. */
const analysisName = (entry) => entry.name || `Analysis of ${dayOf(entry.created ?? entry.updated)}`;

/** The analysis on the page and the others that are kept: begin a new one, open another, delete this one. */
function drawAnalysis() {
  const box = byId('analysis');
  if (!app.kept) {
    fill(box);
    box.hidden = true;
    return;
  }
  box.hidden = false;
  const busy = Boolean(app.running);
  // What the analysis lacks on the page, and what of the page is not kept, each with the reason.
  const lacking = whyNotKept({
    missing: app.analysis?.missing ?? [],
    unkept: analysisNow().files.filter((file) => !file.copied),
    served: Boolean(app.keptIn),
    addedByHand: ADDED_BY_HAND,
  });
  // In the browser of this computer, or in a folder of the computer that serves the page.
  const where = app.keptIn ? `in ${app.keptIn}, on the computer that serves this page` : 'on this computer';
  const status = app.changedElsewhere === 'changed' ? `Not kept: ${app.notKept.replace(/\.$/, '')}. Keep what is on this page as a new analysis, or open the kept one again.`
    : app.changedElsewhere === 'deleted' ? `Not kept: ${app.notKept.replace(/\.$/, '')}. Keep what is on this page as a new analysis to have it kept.`
    : app.notKept ? `Not kept: ${app.notKept.replace(/\.$/, '')}. The next change tries again.`
    : app.keeping ? `Being kept ${where}…`
      : !app.analysis ? (app.keptIn ? `Once it has files, the analysis is kept ${where}.` : 'Will be kept on this computer once it has files.')
        : app.keptIn ? `Kept ${where}. Every browser that opens this page finds it there.`
          : 'Kept on this computer. It is here again when you come back.';
  const remove = h('button', {
    type: 'button', class: 'quiet danger', disabled: busy || !app.analysis,
    onclick: (event) => {
      // Asked twice: what is deleted is gone.
      if (event.currentTarget.dataset.sure === 'yes') deleteAnalysis();
      else {
        event.currentTarget.dataset.sure = 'yes';
        event.currentTarget.textContent = 'Delete it for good?';
      }
    },
  }, 'Delete this analysis');
  fill(box,
    h('h2', {}, 'Analysis'),
    h('p', { class: 'help', id: 'analysis-status' }, status),
    app.changedElsewhere ? h('div', { class: 'analysis-actions' },
      h('button', { type: 'button', id: 'keep-as-new', disabled: busy, onclick: keepAsNew }, 'Keep as a new analysis'),
      app.changedElsewhere === 'changed' ? h('button', { type: 'button', class: 'quiet', id: 'open-kept', disabled: busy, onclick: () => openAnalysis(app.analysis.id) }, 'Open the kept one') : null) : null,
    lacking.map((said) => h('p', { class: 'help missing' }, said)),
    app.unopened ? h('p', { class: 'help missing' }, app.unopened) : null,
    h('div', { class: 'analysis-actions' },
      h('button', { type: 'button', class: 'quiet', id: 'new-analysis', disabled: busy || (!app.analysis && analysisNow().files.length === 0), onclick: newAnalysis }, 'New analysis'),
      remove),
    app.others.length > 0 ? h('label', { class: 'earlier' }, h('span', {}, 'Open an earlier analysis'),
      h('select', {
        id: 'earlier-analyses', disabled: busy,
        onchange: (event) => { if (event.currentTarget.value) openAnalysis(event.currentTarget.value); },
      },
      h('option', { value: '' }, `${app.others.length} kept`),
      app.others.map((entry) => h('option', { value: entry.id }, `${analysisName(entry)} · ${dayOf(entry.updated)} · ${entry.steps.length} step${entry.steps.length === 1 ? '' : 's'} · ${sizeOf(entry.bytes)}`)))) : null);
}

/** Whether a step has run to its end. */
const isDone = (id) => app.runs.get(id)?.status === 'done';

/**
 * An analysis in which no step has run shows the step its files are
 * for, until a step is chosen by hand: with the two files of a
 * paired-end run "Merge read pairs", with merged reads and their index
 * sheet "Split reads into donors".
 */
function beginWhereTheFilesAre() {
  if (app.chose || app.running || app.series.running || app.current === COMMANDS || STEPS.some((step) => isDone(step.id))) return;
  app.current = stepToBegin(STEPS, isDone, (id) => commandLine(commandOf(id), stateOf(id).values).missing.length === 0);
  app.tab = 'messages';
}

function show(key) {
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
  explained(byId('local'), 'The program itself was loaded into this page and runs on your computer. Files you add are opened by your browser and are not sent to a server. What the steps write is kept in the storage of this browser on this computer, so that the analysis is here again on the next visit; "Delete this analysis" removes it from there. Download what you want to keep elsewhere.');
  await learnUsualValues();
  app.files.addEventListener('change', async () => {
    suggestInputs();
    beginWhereTheFilesAre();
    await rebuildPlate();
    drawAll();
  });
  byId('add-files').addEventListener('click', () => chooseFiles());
  byId('find-file').addEventListener('input', drawFiles);
  byId('load-example').addEventListener('click', loadExample);
  byId('all-commands').addEventListener('click', () => show(COMMANDS));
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
  // Analyses are kept in the folder of the server of this page when it has one, else in this browser.
  const served = servedFolder();
  const folder = served?.folder ?? await storedFolder();
  app.kept = folder ? new Kept(folder) : null;
  app.keptIn = served?.shown ?? null;
  if (app.keptIn) {
    // The note in the header says where files go.
    // The note in the header says where files go, and its colour that they leave this computer.
    byId('local').classList.add('away');
    [...byId('local').childNodes].filter((node) => node.nodeType === Node.TEXT_NODE && node.textContent.trim()).forEach((node) => { node.textContent = ' Your files are kept on the server of this page '; });
    explained(byId('local'), `The program itself was loaded into this page and runs on your computer. The files you add and what the steps write are sent to the computer that serves this page and kept there in the folder ${app.keptIn}, each file up to ${sizeOf(LARGEST_SERVED)}. Everyone who opens this page finds the analyses there and can open or delete them. Nothing is sent anywhere else.`);
  }
  await listOthers();
  byId('starting').hidden = true;
  byId('app').hidden = false;
  // The analysis that was worked on last is on the page again. A folder
  // of the server holds the analyses of everyone: there it is the one
  // this browser worked on last.
  const last = app.keptIn ? app.others.find((entry) => entry.id === rememberedAnalysis()) : app.others[0];
  if (!last || !(await openAnalysis(last.id))) drawAll();
}

// For the tests in a browser: what the page knows.
window.immunediscover = app;
start();
