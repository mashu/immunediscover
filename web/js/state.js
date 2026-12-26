// The state of the page: what the page brings itself, and the analysis
// that is on it.
//
// An analysis (`Analysis`) is one object: its files, the forms and runs
// of its steps, the plate gathered from what they wrote, what is shown
// of it and how it is kept. Whoever works for an analysis over a time (a
// step that runs, rows that are sorted, files that are kept) takes the
// object when the work begins and reads and writes nothing else.
// Putting another analysis on the page (`PageState.put`) is putting
// another object there: what is still written into the one before
// reaches no other.
//
// What others have to wait for is set and taken off by one method each,
// however the work ends: a step being run (`Analysis.whileRunning`), the
// ticked steps being run in a row (`Series.run`), the analysis being
// written where it is kept (`Analysis.whileKept`), and something being
// fetched that changes what is on the page, as another analysis
// (`PageState.whileLoading`). Nobody sets such a mark by hand.

import { nothing } from './excluded.js';
import { Files } from './files.js';
import { STEPS, stepById } from './pipeline.js';
import { PlateModel } from './platemodel.js';
import { resultName } from './series.js';
import { commandName, findCommand, roleOf } from './spec.js';

/** The id of the argument of `command` with the long name `long`, or undefined. */
const idOf = (command, long) => command?.arguments.find((argument) => argument.long === long)?.id;

/**
 * The files a step writes under names the page gives them: its result
 * and the tables beside it, `[[id of the argument, name]]`, without the
 * name of the plate (`resultName`).
 */
export const namedFiles = (step, command) => [
  ...Object.entries(step?.results ?? {}),
  ...Object.entries(step?.beside ?? {}).map(([long, name]) => [idOf(command, long), name]).filter(([id]) => id),
];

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
 * last one ended (`{ kind: 'done' | 'failed' | 'stopped' | 'lacking' |
 * 'outdated' | 'few', step }`).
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

/** Everything of one analysis: what was added, what was set and run, what is shown of it, and how it is kept. */
export class Analysis {
  #running = null;
  #writes = 0;

  /**
   * An analysis in which nothing was done. `commandOf(key)` gives the
   * command behind a step or command; `files` are the files the page
   * brings itself, `[{ path, blob, from }]`.
   */
  constructor({ commandOf, files = [] }) {
    this.commandOf = commandOf;
    this.files = new Files();
    this.files.bring(files);
    /** path -> `{ added, table }`: the tables read, kept until the file changes */
    this.tables = new Map();
    this.model = new PlateModel();
    /** what the plate could not show of the files it was gathered from, as sentences (`plateFrom`) */
    this.plateNotes = [];
    /** key (a step id, or "cmd:" and a command name) -> the state of its form and its last run */
    this.runs = new Map();
    /** the name of the plate, put in front of the names of the results */
    this.name = '';
    this.series = new Series();
    /** the step or command that is shown */
    this.current = STEPS[0].id;
    /** whether the step that is shown was chosen by hand: until then it is the step the files are for */
    this.chose = false;
    /** the tab of the results that is open */
    this.tab = 'summary';
    /** the file shown in the tab "Tables" */
    this.shownFile = null;
    /** how the plate is shown */
    this.plate = { metric: null, plate: 0, selected: null, log: false, animate: false };
    /** the text typed to find a donor or an allele by its name in the tab "Excluded" */
    this.find = { donors: '', alleles: '' };
    /** the name it is kept under, once it was to be kept (kept.js `newId`), and when it was begun */
    this.id = null;
    this.created = null;
    /** the files that are part of it and that the page does not hold, as `open` of kept.js gives them */
    this.missing = [];
    /** what was kept of it last, as text to compare it with (keeping.js), or null when nothing was */
    this.asKept = null;
    /** why it could not be kept the last time, or null */
    this.notKept = null;
    /** `'changed'` or `'deleted'` when it was not kept because another tab or browser changed or deleted it since (kept.js `ChangedElsewhere`), else null */
    this.changedElsewhere = null;
  }

  /** The key of the step or command that is being run, from the moment it is asked for until what it wrote is taken in, or null. */
  get running() {
    return this.#running;
  }

  /** Whether a step or command is being run, by itself or with the ticked steps. */
  get busy() {
    return this.#running !== null || this.series.running;
  }

  /** Do `work`, the run of the step or command `key`, with the analysis marked as running it until the work ends. */
  async whileRunning(key, work) {
    this.#running = key;
    try {
      return await work();
    } finally {
      this.#running = null;
    }
  }

  /** Whether it is being written where it is kept. */
  get beingKept() {
    return this.#writes > 0;
  }

  /** Do `work`, which writes the analysis where it is kept, with the analysis marked as being written until the work ends. */
  async whileKept(work) {
    this.#writes += 1;
    try {
      return await work();
    } finally {
      this.#writes -= 1;
    }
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
      // One that was taken away by hand is there, as undefined.
      for (const [long, value] of Object.entries(step?.set ?? {})) {
        const id = idOf(this.commandOf(key), long);
        if (id && !(id in state.values)) state.values[id] = value;
      }
      return state;
    }
    const command = this.commandOf(key);
    const values = {};
    for (const [long, value] of Object.entries(step?.set ?? {})) {
      values[idOf(command, long)] = value;
    }
    const named = namedFiles(step, command);
    for (const [id, name] of named) values[id] = resultName(this.name, name);
    for (const argument of command.arguments) {
      if (roleOf(argument) !== 'result' || argument.kind !== 'positional' || values[argument.id]) continue;
      const ending = /fasta/.test(commandName(command)) ? '.fasta' : '.tsv';
      values[argument.id] = `${command.path.join('-')}${argument.value_name === 'SUMMARY' ? '-summary' : ''}${ending}`;
    }
    // `auto`: the names the page gave the files of the step, to tell them from names typed by hand.
    // `ran`: the values its last run that ended well was given (`ranWith` in steps.js).
    state = {
      values, picked: new Set(), status: 'idle', screen: null, produced: [], seconds: null, error: null, ran: null, auto: Object.fromEntries(named.map(([id]) => [id, values[id]])),
      // The donors and alleles left out of what the step passes on, what
      // became of the rows when the program last sorted them and whether
      // it is sorting them now, and what the step read when it ran.
      excluded: nothing(), sorted: null, sorting: false, read: null,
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
}

/**
 * The page: what it brings itself, and the analysis on it. Raises
 * `change` when files of that analysis were added or removed by hand,
 * and `analysis` when another one is on the page.
 */
export class PageState extends EventTarget {
  #analysis = null;
  #loading = null;
  #brought = [];

  constructor() {
    super();
    /** The commands and options, as the program describes them. */
    this.spec = null;
    /** step id -> option name -> { default: …, "-g V": … }: what a step uses for fields left empty */
    this.usual = new Map();
    /** the alleles that come with the page: `{ about, files }` (database.js), or `null` */
    this.builtIn = null;
    /** the groups of files that were folded or unfolded by hand: key (files.js) -> unfolded */
    this.folds = new Map();
    this.put(this.empty());
  }

  /** The command behind a key, as the program describes it. */
  commandOf(key) {
    return findCommand(this.spec, isStep(key) ? stepById(key).command : key.slice(4));
  }

  /** Files that come with the page, `[{ path, blob, from }]`: every analysis has them, and they are part of none. */
  bring(files) {
    this.#brought.push(...files);
    this.#analysis.files.bring(files);
  }

  /** An analysis in which nothing was done, with the files that come with the page. */
  empty() {
    return new Analysis({ commandOf: (key) => this.commandOf(key), files: this.#brought });
  }

  /** The analysis on the page. */
  get analysis() {
    return this.#analysis;
  }

  /** Put `analysis` on the page. */
  put(analysis) {
    this.#analysis = analysis;
    analysis.files.addEventListener('change', () => {
      if (this.#analysis === analysis) this.dispatchEvent(new Event('change'));
    });
    this.dispatchEvent(new Event('analysis'));
  }

  /** What the page is fetching: `{ said, giveUp() }`, or null. */
  get loading() {
    return this.#loading;
  }

  /** Whether the analysis on the page has to stay there as it is: a step of it is being run, or something is being fetched for the page. */
  get busy() {
    return this.#loading !== null || this.#analysis.busy;
  }

  /**
   * Resolves to what `work(signal)` fetches for the page, or to null when
   * it was given up. `said` says what is being fetched. What is fetched
   * is put on the page by the caller, once it is there as a whole:
   * `work` itself changes nothing, as it may still go on for a while
   * after it was given up (`giveUp()` of `loading`, which raises the
   * signal).
   */
  async whileLoading(said, work) {
    const controller = new AbortController();
    const { signal } = controller;
    const givenUp = new Promise((resolve) => signal.addEventListener('abort', () => resolve(null)));
    this.#loading = { said, giveUp: () => controller.abort() };
    try {
      return await Promise.race([work(signal), givenUp]);
    } finally {
      this.#loading = null;
    }
  }
}
