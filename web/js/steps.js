// The steps of an analysis: what each reads and wrote, what it passes on,
// which are out of date, and the plate gathered from what they wrote.
// Every function takes the analysis (state.js).

import { isBuiltIn, suggestionFor } from './database.js';
import { behind, countOf, donorsOfPlate, isNothing, listOf, tablesFor } from './excluded.js';
import { TOO_FEW, shareThrough } from './merge.js';
import { STEPS, stepById } from './pipeline.js';
import { plateFrom } from './platemodel.js';
import { BESIDE, shownFirst, writtenAs, writtenBeside } from './runs.js';
import { cleanName, needsOf, orderOf, resultName, stepToBegin, takenFrom } from './series.js';
import { commandLine } from './spec.js';
import { COMMANDS, METRIC_OF_STEP, isStep, namedFiles } from './state.js';
import { notRead, readTable } from './tables.js';

/**
 * The values the last run of a step that ended well was given: what is
 * shown of its result is read by these, as the form may have been
 * changed since. The values of the form for a step that has none.
 */
export function ranWith(analysis, stepId) {
  const state = analysis.runOf(stepId);
  return state.ran ?? state.values;
}

/** The files the last run of a step or command wrote, as far as they are there: never one of the same name that was added. */
export const written = (analysis, key) => (analysis.runs.get(key)?.produced ?? []).filter((path) => analysis.files.isFrom(path, key));

/** The file that a step wrote for the argument `id` that names it, or null (`written`). */
export function writtenFor(analysis, stepId, id) {
  const files = written(analysis, stepId);
  return writtenAs(ranWith(analysis, stepId)[id], (path) => files.includes(path));
}

/** The table a step wrote, if it has run. */
export function resultPath(analysis, stepId) {
  if (analysis.runs.get(stepId)?.status !== 'done') return null;
  return writtenFor(analysis, stepId, Object.keys(stepById(stepId).results)[0]);
}

/** A table a step wrote beside its result (`BESIDE`), or null. */
export function besidePath(analysis, stepId, ending) {
  return writtenBeside(written(analysis, stepId), ending, resultPath(analysis, stepId));
}

/**
 * What the rows of a step's result are sorted by, when donors or alleles
 * are excluded there: `{ result, choice, stamp }`, with a stamp that is
 * another one once the result or the choice is. Null when the step has
 * no result or excludes nothing.
 */
export function sortedBy(analysis, stepId) {
  const result = resultPath(analysis, stepId);
  const choice = analysis.runs.get(stepId)?.excluded;
  if (!result || isNothing(choice)) return null;
  return { result, choice, stamp: JSON.stringify([result, analysis.files.all.get(result).added, choice.donors, choice.alleles]) };
}

/**
 * The table a step passes on to the steps after it: its result, or,
 * when donors or alleles are excluded there, the result without them.
 * Null when there is no such table: the step has no result, or its rows
 * are not sorted by what is excluded now (`heldBack` says why). The
 * whole result is never given in its place: the next step would work
 * with what was excluded.
 */
export function passedOn(analysis, stepId) {
  const by = sortedBy(analysis, stepId);
  if (!by) return resultPath(analysis, stepId);
  const { includedFile } = tablesFor(by.result);
  return analysis.runs.get(stepId).sorted?.stamp === by.stamp && analysis.files.has(includedFile) ? includedFile : null;
}

/**
 * Why a step that has a result passes nothing on: `{ step, error }`,
 * where `error` says why its rows could not be sorted and is null while
 * they are still to be sorted. Null when it passes something on or has
 * no result.
 */
export function heldBack(analysis, stepId) {
  const by = sortedBy(analysis, stepId);
  if (!by || passedOn(analysis, stepId) !== null) return null;
  const { sorted } = analysis.runs.get(stepId);
  return { step: stepId, error: (sorted?.stamp === by.stamp && sorted.error) || null };
}

/** The step whose result an input of a step (pipeline.js) is taken from: the first of its usual ones that has a result, or undefined. */
const sourceOf = (analysis, input) => (input.from ?? []).find((other) => resultPath(analysis, other) !== null);

/** Why the step `key` lacks one of the arguments `missing` although the step it is taken from has a result (`heldBack`), or null. */
export function heldBackFrom(analysis, key, missing) {
  const inputs = isStep(key) ? stepById(key).inputs : {};
  const sources = missing.map(({ id }) => inputs[id] && sourceOf(analysis, inputs[id])).filter(Boolean);
  return sources.map((source) => heldBack(analysis, source)).find(Boolean) ?? null;
}

/** Whether every input a step or command needs is given. */
export const isReady = (analysis, key) => commandLine(analysis.commandOf(key), analysis.runOf(key).values).missing.length === 0;

/**
 * Name the plate: the files the steps write get the name in front, their
 * results and the tables beside them, where their names were not typed
 * by hand. The files of two plates can then lie in one folder.
 */
export function namePlate(analysis, text) {
  analysis.name = cleanName(text);
  for (const step of STEPS) {
    const state = analysis.runOf(step.id);
    for (const [id, base] of namedFiles(step, analysis.commandOf(step.id))) {
      const next = resultName(analysis.name, base);
      if (state.values[id] === state.auto[id]) state.values[id] = next;
      state.auto[id] = next;
    }
  }
}

/**
 * Fill the inputs of the steps nobody chose by hand with what fits best.
 * An input whose usual step holds its result back stays empty.
 * Returns whether an input is another one than before.
 */
export function suggestInputs(analysis) {
  let anew = false;
  const files = analysis.files.visible().sort((a, b) => b.added - a.added);
  for (const step of STEPS) {
    const state = analysis.runOf(step.id);
    const command = analysis.commandOf(step.id);
    // The genes the step is set to work on decide which known alleles fit.
    const gene = state.values[command.arguments.find((argument) => argument.long === 'gene')?.id];
    for (const [id, given] of Object.entries(step.inputs)) {
      if (state.picked.has(id) && analysis.files.has(state.values[id])) continue;
      // "None", chosen by hand for an input the command can do without, stays.
      const required = command.arguments.find((argument) => argument.id === id)?.required;
      if (state.picked.has(id) && state.values[id] === undefined && !required) continue;
      state.picked.delete(id);
      const input = given.byGene ? given.byGene(gene) : given;
      const source = sourceOf(analysis, input);
      // Among the files that were added (not made by a step), the newest
      // that fits the best pattern; without one, the alleles of the page.
      const path = (source ? passedOn(analysis, source) : suggestionFor(input, files)?.path) ?? undefined;
      if (state.values[id] !== path) anew = true;
      state.values[id] = path;
    }
  }
  return anew;
}

/** A table of an analysis, read once for as long as the file stays the same. */
export async function table(analysis, path) {
  const file = analysis.files.all.get(path);
  if (!file) return { columns: [], rows: [], complete: true };
  const cached = analysis.tables.get(path);
  if (cached && cached.added === file.added) return cached.table;
  const read = await readTable(file.blob, { limit: 2_000_000 });
  analysis.tables.set(path, { added: file.added, table: read });
  return read;
}

/** Gather what the steps wrote into the plate (`plateFrom`). */
export async function rebuildPlate(analysis) {
  const has = (path) => analysis.files.has(path);
  const notes = [];
  // A table that cannot be read is left out of the plate, and the plate says so.
  const read = async (path) => {
    try {
      return path ? await table(analysis, path) : null;
    } catch (error) {
      notes.push(`The table ${path} ${notRead(error)}, and is not shown on the plate.`);
      return null;
    }
  };
  const demultiplexed = resultPath(analysis, 'demultiplex');
  const chosen = (demultiplexed ? ranWith(analysis, 'demultiplex') : analysis.runOf('demultiplex').values).indices;
  const sheet = chosen && has(chosen) ? { name: chosen, blob: analysis.files.blob(chosen) } : null;
  const parts = {};
  if (demultiplexed) {
    parts.wells = await read(besidePath(analysis, 'demultiplex', BESIDE.wells));
    parts.sheet = sheet;
  } else {
    // A sheet that was chosen but not run here still says which indices
    // the wells of the other tables had.
    parts.indices = sheet;
  }
  if (resultPath(analysis, 'exact')) {
    parts.known = await read(resultPath(analysis, 'exact'));
    // What the marks of possible spill-over rest on, written beside the result.
    parts.rests = await read(writtenFor(analysis, 'exact', 'spill_output'));
  }
  if (resultPath(analysis, 'alleles')) parts.found = await read(resultPath(analysis, 'alleles'));
  if (resultPath(analysis, 'genotype')) {
    // Started at this step with a table of alleles from elsewhere: that
    // table says which donor is in which well, and what it carries.
    const given = ranWith(analysis, 'genotype').input;
    if (!resultPath(analysis, 'alleles') && !resultPath(analysis, 'exact') && given && has(given)) {
      const alleles = await read(given);
      if (alleles?.columns.includes('allele_name')) parts.found = alleles;
    }
    parts.genotypes = await read(resultPath(analysis, 'genotype'));
  }
  const plate = await plateFrom(parts);
  analysis.model = plate.model;
  analysis.plateNotes = [...notes, ...plate.notes];
  if (analysis.plate.selected && !analysis.model.wells.has(analysis.plate.selected)) analysis.plate.selected = null;
}

/** A file as a step read it: its name and when it came to the analysis. The files the page brings come anew with every visit. */
function stampOf(analysis, path) {
  const file = path ? analysis.files.all.get(path) : null;
  return file ? (isBuiltIn(file) ? path : `${path}#${file.added}`) : '';
}

/** What a step reads now, by its inputs. */
export const readNow = (analysis, stepId) => Object.fromEntries(Object.keys(stepById(stepId).inputs).map((id) => [id, stampOf(analysis, analysis.runOf(stepId).values[id])]));

/** The steps that were run before what they read changed (excluded.js). */
export function lateSteps(analysis) {
  return behind(STEPS.map((step) => {
    const state = analysis.runs.get(step.id);
    const from = Object.entries(step.inputs).flatMap(([id, input]) => (input.from ?? []).filter((other) => state?.values[id] && passedOn(analysis, other) === state.values[id]));
    return { id: step.id, done: state?.status === 'done', read: state?.read, reads: state ? readNow(analysis, step.id) : {}, from };
  }));
}

/** The steps at which each donor is excluded: donor -> the names of the steps. */
export function excludedDonors(analysis) {
  const steps = new Map();
  for (const step of STEPS) {
    for (const donor of analysis.runs.get(step.id)?.excluded.donors ?? []) steps.set(donor, [...(steps.get(donor) ?? []), step.name]);
  }
  return steps;
}

/**
 * A step that passes reads on and let fewer than half of them through:
 * `{ share, what }`, or null. The step is then shown as failed, although
 * it ran: what it wrote is too little to go on with unseen. The counts
 * are those the program wrote beside the result.
 */
export async function tooFewOf(analysis, key) {
  const shareOf = async (ending, kept, count) => {
    const path = besidePath(analysis, key, ending);
    return path ? shareThrough(await table(analysis, path), kept, count) : null;
  };
  const [share, what] = key === 'merge' ? [await shareOf(BESIDE.pairs, 'merged', 'pairs'), 'of the read pairs were merged']
    : key === 'demultiplex' ? [await shareOf(BESIDE.outcomes, 'given to a donor', 'reads'), 'of the reads were given to a donor']
      : [null, null];
  return share !== null && share < TOO_FEW ? { share, what } : null;
}

/** The donors and alleles of a step's result to choose from, or null when it has neither. */
export async function excludableOf(analysis, key) {
  const state = analysis.runs.get(key);
  const result = state?.status === 'done' ? resultPath(analysis, key) : null;
  if (!result) return null;
  // The table of reads is too large to go through: the plate knows its donors.
  const list = key === 'demultiplex' ? { donors: donorsOfPlate(analysis.model), alleles: [], reads: true } : listOf(await table(analysis, result));
  // Where the table does not say them, the plate knows the wells of a donor, and it knows their reads.
  for (const donor of list.donors) {
    if (donor.wells.length === 0) donor.wells = analysis.model.wellsOf(donor.name).filter((well) => well.isPlaced).map((well) => well.well);
    const reads = donor.wells.map((well) => analysis.model.wells.get(well)?.reads ?? null).filter((count) => count !== null);
    if (!list.reads && reads.length > 0) donor.reads = reads.reduce((sum, count) => sum + count, 0);
  }
  return list.donors.length + list.alleles.length + countOf(state.excluded) > 0 ? list : null;
}

/** What every ticked step still lacks that no ticked step before it writes. */
export function lackingOfTicked(analysis) {
  const before = new Set();
  const lacking = [];
  for (const step of orderOf(STEPS, analysis.series.chosen)) {
    const needs = needsOf(step, commandLine(analysis.commandOf(step.id), analysis.runOf(step.id).values).missing, before);
    if (needs.lacking.length > 0) lacking.push({ step, lacking: needs.lacking });
    before.add(step.id);
  }
  return lacking;
}

/** The name of the ticked step that writes what `argument` of the step `key` reads, if there is one. */
export function writtenBy(analysis, key, argument) {
  const series = analysis.series;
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
export function beginWhereTheFilesAre(analysis) {
  const isDone = (id) => analysis.isDone(id);
  if (analysis.chose || analysis.busy || analysis.current === COMMANDS || STEPS.some((step) => isDone(step.id))) return;
  analysis.current = stepToBegin(STEPS, isDone, (id) => isReady(analysis, id));
  analysis.tab = 'messages';
}

/**
 * Show what the step or command that is shown wrote: the first of its
 * results in the tab "Tables", and on the plate what it found.
 */
export function showWritten(analysis) {
  const key = analysis.current;
  const state = key === COMMANDS ? null : analysis.runOf(key);
  const files = written(analysis, key);
  if (files.length > 0) analysis.shownFile = shownFirst(files, isStep(key) ? resultPath(analysis, key) : null);
  if (state?.status === 'done' && METRIC_OF_STEP[key]) analysis.plate.metric = METRIC_OF_STEP[key];
}
