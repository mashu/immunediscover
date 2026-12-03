// Running several steps one after the other, and naming what they write.
//
// Nothing here draws: these are the rules the page follows. A step of a
// series is run exactly as its own form is set; what a step needs is
// either a file on the page or the result of a step that runs before it
// in the same series.

import { roleOf } from './spec.js';

/**
 * A name of a plate as it can stand in a file name: letters, digits,
 * dots, hyphens and underscores; everything else becomes a hyphen.
 */
export function cleanName(text) {
  return String(text ?? '')
    .trim()
    .replace(/[^A-Za-z0-9._-]+/g, '-')
    .replace(/^[-.]+|-+$/g, '');
}

/**
 * The name a result gets: the name of the plate, a hyphen and what the
 * step calls its result ("plate7-alleles.tsv"); without a name of the
 * plate, what the step calls it.
 */
export function resultName(plateName, base) {
  const name = cleanName(plateName);
  return name ? `${name}-${base}` : base;
}

/** The steps of `steps` that are ticked, in the order of the pipeline. */
export function orderOf(steps, chosen) {
  return steps.filter((step) => chosen.has(step.id));
}

/**
 * What a ticked step still needs before the series can start.
 * `missing` are the arguments the command line lacks (`commandLine`),
 * `before` the ids of the ticked steps that run before this one.
 * Returns `{ fromSteps, lacking }`: the inputs an earlier step of the
 * series will write, as `{ argument, from }` with the id of that step,
 * and the arguments nothing provides.
 */
export function needsOf(step, missing, before) {
  const fromSteps = [];
  const lacking = [];
  for (const argument of missing) {
    const from = (step.inputs?.[argument.id]?.from ?? []).find((id) => before.has(id));
    if (from) fromSteps.push({ argument, from });
    else lacking.push(argument);
  }
  return { fromSteps, lacking };
}

/**
 * The inputs of a step for the series: each file the command reads that
 * the step names, with the earlier ticked step whose result it takes
 * (`from`, or null when a file of the page is to be chosen).
 */
export function inputsOf(step, command, before) {
  return command.arguments
    .filter((argument) => roleOf(argument) === 'input' && step.inputs?.[argument.id])
    .map((argument) => ({ argument, from: (step.inputs[argument.id].from ?? []).find((id) => before.has(id)) ?? null }));
}

/**
 * The options of a command that are set in its form, as they would be
 * typed: `["--gene V", "--min-count 5"]`. Files to read and names of
 * results are left out: the series shows those on their own.
 */
export function optionsSet(command, values) {
  const several = (value) => (Array.isArray(value) ? value : [value]);
  const set = [];
  for (const argument of command.arguments) {
    if (argument.kind === 'positional' || !argument.long) continue;
    const role = roleOf(argument);
    if (role === 'input' || role === 'result') continue;
    const value = values[argument.id];
    if (value === undefined || value === null || value === false || value === '') continue;
    if (Array.isArray(value) && value.length === 0) continue;
    set.push(value === true ? `--${argument.long}` : `--${argument.long} ${several(value).join(' ')}`);
  }
  return set;
}
