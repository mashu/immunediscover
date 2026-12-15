// The steps of the analysis on the page: what each reads and wrote, what
// it passes on, which are out of date, and the plate gathered from what
// they wrote. Every function takes the state of the page (state.js).

import { isBuiltIn, suggestionFor } from './database.js';
import { behind, countOf, donorsOfPlate, isNothing, listOf, tablesFor } from './excluded.js';
import { TOO_FEW, shareThrough } from './merge.js';
import { STEPS, stepById } from './pipeline.js';
import { plateFrom } from './platemodel.js';
import { BESIDE, shownFirst, writtenAs, writtenBeside } from './runs.js';
import { cleanName, needsOf, orderOf, resultName, stepToBegin, takenFrom } from './series.js';
import { commandLine } from './spec.js';
import { COMMANDS, METRIC_OF_STEP, isStep } from './state.js';
import { notRead, readTable } from './tables.js';

/** The table a step wrote, if it has run. */
export function resultPath(page, stepId) {
  const state = page.runs.get(stepId);
  if (!state || state.status !== 'done') return null;
  // The name it was run with: the form may have been given another since.
  const name = state.wrote ?? state.values[Object.keys(stepById(stepId).results)[0]];
  return writtenAs(name, (path) => page.files.has(path));
}

/** A table a step wrote beside its result (`BESIDE`), or null. */
export function besidePath(page, stepId, ending) {
  const state = page.runs.get(stepId);
  return state ? writtenBeside(state.produced.filter((path) => page.files.has(path)), ending, resultPath(page, stepId)) : null;
}

/**
 * The table a step passes on to the steps after it: its result, or,
 * when donors or alleles are excluded there, the result without them.
 */
export function passedOn(page, stepId) {
  const result = resultPath(page, stepId);
  if (!result || isNothing(page.runs.get(stepId).excluded)) return result;
  const { includedFile } = tablesFor(result);
  return page.files.has(includedFile) ? includedFile : result;
}

/** Whether every input a step or command needs is given. */
export const isReady = (page, key) => commandLine(page.commandOf(key), page.runOf(key).values).missing.length === 0;

/**
 * Name the plate: the results of the steps get the name in front, where
 * their names were not typed by hand.
 */
export function namePlate(page, text) {
  page.name = cleanName(text);
  for (const step of STEPS) {
    const state = page.runOf(step.id);
    for (const [id, base] of Object.entries(step.results)) {
      const next = resultName(page.name, base);
      if (state.values[id] === state.auto[id]) state.values[id] = next;
      state.auto[id] = next;
    }
  }
}

/** Fill the inputs of the steps nobody chose by hand with what fits best. */
export function suggestInputs(page) {
  const files = page.files.visible().sort((a, b) => b.added - a.added);
  for (const step of STEPS) {
    const state = page.runOf(step.id);
    const command = page.commandOf(step.id);
    // The genes the step is set to work on decide which known alleles fit.
    const gene = state.values[command.arguments.find((argument) => argument.long === 'gene')?.id];
    for (const [id, given] of Object.entries(step.inputs)) {
      if (state.picked.has(id) && page.files.has(state.values[id])) continue;
      // "None", chosen by hand for an input the command can do without, stays.
      const required = command.arguments.find((argument) => argument.id === id)?.required;
      if (state.picked.has(id) && state.values[id] === undefined && !required) continue;
      state.picked.delete(id);
      const input = given.byGene ? given.byGene(gene) : given;
      const earlier = (input.from ?? []).map((other) => passedOn(page, other)).find(Boolean);
      // Among the files that were added (not made by a step), the newest
      // that fits the best pattern; without one, the alleles of the page.
      const fitting = suggestionFor(input, files);
      state.values[id] = earlier ?? fitting?.path ?? undefined;
    }
  }
}

/** A table of the page, read once for as long as the file stays the same. */
export async function table(page, path) {
  const file = page.files.all.get(path);
  if (!file) return { columns: [], rows: [], complete: true };
  const cached = page.tables.get(path);
  if (cached && cached.added === file.added) return cached.table;
  const read = await readTable(file.blob, { limit: 2_000_000 });
  page.tables.set(path, { added: file.added, table: read });
  return read;
}

/** Gather what the steps wrote into the plate (`plateFrom`). */
export async function rebuildPlate(page) {
  const has = (path) => page.files.has(path);
  const notes = [];
  // A table that cannot be read is left out of the plate, and the plate says so.
  const read = async (path) => {
    try {
      return path ? await table(page, path) : null;
    } catch (error) {
      notes.push(`The table ${path} ${notRead(error)}, and is not shown on the plate.`);
      return null;
    }
  };
  const chosen = page.runOf('demultiplex').values.indices;
  const sheet = chosen && has(chosen) ? { name: chosen, blob: page.files.blob(chosen) } : null;
  const demultiplexed = resultPath(page, 'demultiplex');
  const parts = {};
  if (demultiplexed) {
    parts.wells = await read(besidePath(page, 'demultiplex', BESIDE.wells));
    parts.sheet = sheet;
  } else {
    // A sheet that was chosen but not run here still says which indices
    // the wells of the other tables had.
    parts.indices = sheet;
  }
  if (resultPath(page, 'exact')) {
    parts.known = await read(resultPath(page, 'exact'));
    // What the marks of possible spill-over rest on, written beside the result.
    parts.rests = await read(writtenAs(page.runOf('exact').values.spill_output, has));
  }
  if (resultPath(page, 'alleles')) parts.found = await read(resultPath(page, 'alleles'));
  if (resultPath(page, 'genotype')) {
    // Started at this step with a table of alleles from elsewhere: that
    // table says which donor is in which well, and what it carries.
    const given = page.runOf('genotype').values.input;
    if (!resultPath(page, 'alleles') && !resultPath(page, 'exact') && given && has(given)) {
      const alleles = await read(given);
      if (alleles?.columns.includes('allele_name')) parts.found = alleles;
    }
    parts.genotypes = await read(resultPath(page, 'genotype'));
  }
  const plate = await plateFrom(parts);
  page.model = plate.model;
  page.plateNotes = [...notes, ...plate.notes];
  if (page.plate.selected && !page.model.wells.has(page.plate.selected)) page.plate.selected = null;
}

/** A file as a step read it: its name and when it came to the page. The files of the page itself come anew with every visit. */
function stampOf(page, path) {
  const file = path ? page.files.all.get(path) : null;
  return file ? (isBuiltIn(file) ? path : `${path}#${file.added}`) : '';
}

/** What a step reads now, by its inputs. */
export const readNow = (page, stepId) => Object.fromEntries(Object.keys(stepById(stepId).inputs).map((id) => [id, stampOf(page, page.runOf(stepId).values[id])]));

/** The steps that were run before what they read changed (excluded.js). */
export function lateSteps(page) {
  return behind(STEPS.map((step) => {
    const state = page.runs.get(step.id);
    const from = Object.entries(step.inputs).flatMap(([id, input]) => (input.from ?? []).filter((other) => state?.values[id] && passedOn(page, other) === state.values[id]));
    return { id: step.id, done: state?.status === 'done', read: state?.read, reads: state ? readNow(page, step.id) : {}, from };
  }));
}

/** The steps at which each donor is excluded: donor -> the names of the steps. */
export function excludedDonors(page) {
  const steps = new Map();
  for (const step of STEPS) {
    for (const donor of page.runs.get(step.id)?.excluded.donors ?? []) steps.set(donor, [...(steps.get(donor) ?? []), step.name]);
  }
  return steps;
}

/**
 * A step that passes reads on and let fewer than half of them through:
 * `{ share, what }`, or null. The step is then shown as failed, although
 * it ran: what it wrote is too little to go on with unseen. The counts
 * are those the program wrote beside the result.
 */
export async function tooFewOf(page, key) {
  const shareOf = async (ending, kept, count) => {
    const path = besidePath(page, key, ending);
    return path ? shareThrough(await table(page, path), kept, count) : null;
  };
  const [share, what] = key === 'merge' ? [await shareOf(BESIDE.pairs, 'merged', 'pairs'), 'of the read pairs were merged']
    : key === 'demultiplex' ? [await shareOf(BESIDE.outcomes, 'given to a donor', 'reads'), 'of the reads were given to a donor']
      : [null, null];
  return share !== null && share < TOO_FEW ? { share, what } : null;
}

/** The donors and alleles of a step's result to choose from, or null when it has neither. */
export async function excludableOf(page, key) {
  const state = page.runs.get(key);
  const result = state?.status === 'done' ? resultPath(page, key) : null;
  if (!result) return null;
  // The table of reads is too large to go through: the plate knows its donors.
  const list = key === 'demultiplex' ? { donors: donorsOfPlate(page.model), alleles: [], reads: true } : listOf(await table(page, result));
  // Where the table does not say them, the plate knows the wells of a donor, and it knows their reads.
  for (const donor of list.donors) {
    if (donor.wells.length === 0) donor.wells = page.model.wellsOf(donor.name).map((well) => well.well);
    const reads = donor.wells.map((well) => page.model.wells.get(well)?.reads ?? null).filter((count) => count !== null);
    if (!list.reads && reads.length > 0) donor.reads = reads.reduce((sum, count) => sum + count, 0);
  }
  return list.donors.length + list.alleles.length + countOf(state.excluded) > 0 ? list : null;
}

/** What every ticked step still lacks that no ticked step before it writes. */
export function lackingOfTicked(page) {
  const before = new Set();
  const lacking = [];
  for (const step of orderOf(STEPS, page.series.chosen)) {
    const needs = needsOf(step, commandLine(page.commandOf(step.id), page.runOf(step.id).values).missing, before);
    if (needs.lacking.length > 0) lacking.push({ step, lacking: needs.lacking });
    before.add(step.id);
  }
  return lacking;
}

/** The name of the ticked step that writes what `argument` of the step `key` reads, if there is one. */
export function writtenBy(page, key, argument) {
  const series = page.series;
  if (!isStep(key) || !series.chosen.has(key)) return null;
  const order = orderOf(STEPS, series.chosen).map((step) => step.id);
  const from = takenFrom(stepById(key), argument, new Set(order.slice(0, order.indexOf(key))));
  return from ? stepById(from).name : null;
}

/**
 * An analysis in which no step has run shows the step its files are
 * for, until a step is chosen by hand: with the two files of a
 * paired-end run "Merge read pairs", with merged reads and their index
 * sheet "Split reads into donors".
 */
export function beginWhereTheFilesAre(page) {
  const isDone = (id) => page.isDone(id);
  if (page.chose || page.busy || page.series.running || page.current === COMMANDS || STEPS.some((step) => isDone(step.id))) return;
  page.current = stepToBegin(STEPS, isDone, (id) => isReady(page, id));
  page.tab = 'messages';
}

/**
 * Show what the step or command on the page wrote: the first of its
 * results in the tab "Tables", and on the plate what it found.
 */
export function showWritten(page) {
  const key = page.current;
  const state = key === COMMANDS ? null : page.runOf(key);
  if (state?.produced.length) page.shownFile = shownFirst(state.produced, isStep(key) ? resultPath(page, key) : null);
  if (state?.status === 'done' && METRIC_OF_STEP[key]) page.plate.metric = METRIC_OF_STEP[key];
}
