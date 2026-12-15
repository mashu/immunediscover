// The state of the page: the files, the steps with their forms and runs,
// the plate gathered from what they wrote, and what is shown.
//
// What the page is doing that others have to wait for is set and taken
// off by one method each, however the work ends: a step being run
// (`whileRunning`) and the ticked steps being run in a row (`Series.run`).
// Nobody sets such a mark by hand. Running (workflow.js) and keeping
// (keeping.js) have marks of their own, which they keep to themselves.

import { nothing } from './excluded.js';
import { Files } from './files.js';
import { ofAnalysis } from './kept.js';
import { STEPS, stepById } from './pipeline.js';
import { PlateModel } from './platemodel.js';
import { resultName } from './series.js';
import { commandName, findCommand, roleOf } from './spec.js';

/** The key of the list of all commands, which the page shows instead of a step. */
export const COMMANDS = 'commands';

/** Whether a key (a step id, "cmd:" and a command name, or `COMMANDS`) is a step. */
export const isStep = (key) => !key.startsWith('cmd:') && key !== COMMANDS;

/** The view of the plate that shows what a step found. */
export const METRIC_OF_STEP = { demultiplex: 'reads', exact: 'known', alleles: 'new', genotype: 'heterozygous' };

/** The steps whose result the page sums up. */
export const SUMMED_UP = new Set([...Object.keys(METRIC_OF_STEP), 'merge', 'haplotypes', 'dgenes', 'genome', 'chimera']);

/**
 * The steps that are ticked to be run one after the other, whether such
 * a run is going on, the steps it runs and how far it is, and how the
 * last one ended (`{ kind: 'done' | 'failed' | 'stopped' | 'lacking' | 'few', step }`).
 */
export class Series {
  #running = false;

  constructor(chosen = []) {
    this.chosen = new Set(chosen);
    this.order = [];
    this.at = 0;
    this.outcome = null;
  }

  get running() {
    return this.#running;
  }

  /** Tick a step, or take its tick off: how the last run ended is then old news. */
  tick(id, on) {
    if (on) this.chosen.add(id);
    else this.chosen.delete(id);
    this.outcome = null;
  }

  /** Tick these steps and no others. */
  choose(ids) {
    this.chosen = new Set(ids);
  }

  /**
   * Run the steps of `order` (ids): `work()` runs them, moving `at` on,
   * and resolves to how the run ended, or null when every step ended
   * well.
   */
  async run(order, work) {
    Object.assign(this, { order, at: 0, outcome: null });
    this.#running = true;
    try {
      this.outcome = (await work()) ?? { kind: 'done' };
    } finally {
      this.#running = false;
    }
  }
}

export class PageState {
  #running = null;

  constructor() {
    /** The commands and options, as the program describes them. */
    this.spec = null;
    this.files = new Files();
    /** path -> `{ added, table }`: the tables read, kept until the file changes */
    this.tables = new Map();
    this.model = new PlateModel();
    /** what the plate could not show of the files it was gathered from, as sentences (`plateFrom`) */
    this.plateNotes = [];
    /** key (a step id, or "cmd:" and a command name) -> the state of its form and its last run */
    this.runs = new Map();
    /** step id -> option name -> { default: …, "-g V": … }: what a step uses for fields left empty */
    this.usual = new Map();
    /** the alleles that come with the page: `{ about, files }` (database.js), or `null` */
    this.builtIn = null;
    /** the name of the plate, put in front of the names of the results */
    this.name = '';
    this.series = new Series();
    /** the step or command on the page */
    this.current = STEPS[0].id;
    /** whether the step on the page was chosen by hand: until then the page shows the step the files are for */
    this.chose = false;
    /** the tab of the results that is open */
    this.tab = 'summary';
    /** the file shown in the tab "Tables" */
    this.shownFile = null;
    /** how the plate is shown */
    this.plate = { metric: null, plate: 0, selected: null, log: false, animate: false };
    /** the text typed to find a donor or an allele by its name in the tab "Excluded" */
    this.find = { donors: '', alleles: '' };
    /** the groups of files that were folded or unfolded by hand: key (files.js) -> unfolded */
    this.folds = new Map();
  }

  /** The key of the step or command whose run the program is busy with, or null. */
  get running() {
    return this.#running;
  }

  get busy() {
    return this.#running !== null;
  }

  /** Do `work`, the run of the step or command `key`, with the page marked as running it until the work ends. */
  async whileRunning(key, work) {
    this.#running = key;
    try {
      return await work();
    } finally {
      this.#running = null;
    }
  }

  /** The command behind a key, as the program describes it. */
  commandOf(key) {
    return findCommand(this.spec, isStep(key) ? stepById(key).command : key.slice(4));
  }

  /**
   * The form and the last run of a step or command, made the first time
   * it is asked for: the values the page sets, and names for the results.
   */
  runOf(key) {
    let state = this.runs.get(key);
    // A kept analysis can hold a step the page no longer has: it has no command to ask.
    const step = isStep(key) ? stepById(key) ?? null : null;
    if (state) {
      // A step of an analysis kept before the page set a value has it now.
      for (const [long, value] of Object.entries(step?.set ?? {})) {
        const id = this.commandOf(key)?.arguments.find((argument) => argument.long === long)?.id;
        if (id && !(id in state.values)) state.values[id] = value;
      }
      return state;
    }
    const command = this.commandOf(key);
    const values = {};
    for (const [long, value] of Object.entries(step?.set ?? {})) {
      values[command.arguments.find((argument) => argument.long === long).id] = value;
    }
    for (const argument of command.arguments) {
      if (roleOf(argument) !== 'result' || argument.kind !== 'positional') continue;
      const ending = /fasta/.test(commandName(command)) ? '.fasta' : '.tsv';
      values[argument.id] = step?.results?.[argument.id] ? resultName(this.name, step.results[argument.id]) : `${command.path.join('-')}${argument.value_name === 'SUMMARY' ? '-summary' : ''}${ending}`;
    }
    // `auto`: the names the page gave the results, to tell them from names typed by hand.
    state = {
      values, picked: new Set(), status: 'idle', screen: null, produced: [], seconds: null, error: null, wrote: null, auto: Object.fromEntries(Object.keys(step?.results ?? {}).map((id) => [id, values[id]])),
      // The donors and alleles left out of what the step passes on, what the
      // program said when it last sorted the rows, and what the step read when it ran.
      excluded: nothing(), sorted: null, read: null,
    };
    this.runs.set(key, state);
    return state;
  }

  /** Whether a step has run to its end. */
  isDone(id) {
    return this.runs.get(id)?.status === 'done';
  }

  /** Add files from this computer (`File`s) that came `from` somewhere ("you", "example"); returns their names. */
  addFiles(list, from = 'you') {
    const paths = [];
    for (const file of list) {
      this.files.all.set(file.name, { blob: file, from, added: ++this.files.count });
      paths.push(file.name);
    }
    if (paths.length > 0) this.files.changed();
    return paths;
  }

  /** Take everything of an analysis off the page: the files that come from `own` (where they come from) stay. */
  clear(own) {
    this.runs.clear();
    for (const [path, file] of [...this.files.all]) if (ofAnalysis(file, own)) this.files.all.delete(path);
    this.tables.clear();
    this.model = new PlateModel();
    Object.assign(this, { name: '', current: STEPS[0].id, chose: false, tab: 'summary', shownFile: null });
    this.series = new Series();
    Object.assign(this.plate, { metric: null, plate: 0, selected: null, log: false });
  }
}
