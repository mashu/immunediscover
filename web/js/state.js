// The state of the page: what it holds and what it shows.

import { nothing } from './excluded.js';
import { Files } from './files.js';
import { STEPS, stepById } from './pipeline.js';
import { PlateModel } from './platemodel.js';
import { resultName } from './series.js';
import { commandName, findCommand, roleOf } from './spec.js';

export const COMMANDS = 'commands';

export const METRIC_OF_STEP = { demultiplex: 'reads', exact: 'known', alleles: 'new', genotype: 'heterozygous' };
/** The steps whose result the page sums up. */
export const SUMMED_UP = new Set([...Object.keys(METRIC_OF_STEP), 'merge', 'haplotypes', 'dgenes', 'genome', 'chimera']);

export const app = {
  engine: null,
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

export const isStep = (key) => !key.startsWith('cmd:') && key !== COMMANDS;
export const commandOf = (key) => findCommand(app.spec, isStep(key) ? stepById(key).command : key.slice(4));

export function stateOf(key) {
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

/** Whether a step has run to its end. */
export const isDone = (id) => app.runs.get(id)?.status === 'done';
