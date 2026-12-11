// Running the ticked steps one after the other, and naming what they
// write.
//
// Nothing here draws: these are the rules the page follows. A ticked
// step is run exactly as its own form is set; what it needs is either a
// file on the page or the result of a ticked step that runs before it.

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
    const from = takenFrom(step, argument, before);
    if (from) fromSteps.push({ argument, from });
    else lacking.push(argument);
  }
  return { fromSteps, lacking };
}

/**
 * The ticked step that runs before and writes what `argument` of `step`
 * reads: its id, or null when the file is to be chosen on the page.
 */
export function takenFrom(step, argument, before) {
  return (step.inputs?.[argument.id]?.from ?? []).find((id) => before.has(id)) ?? null;
}

/**
 * The step an analysis begins with: the first, in the usual order, that
 * has not run and has every file it reads; while no step has its files,
 * the first that has not run. `isDone(id)` and `hasInputs(id)` say so
 * for a step.
 */
export function stepToBegin(steps, isDone, hasInputs) {
  const open = steps.filter((step) => !isDone(step.id));
  return (open.find((step) => hasInputs(step.id)) ?? open[0] ?? steps[steps.length - 1]).id;
}

/** The last step, in the usual order, that has run to its end; null when none has. */
export function lastDone(steps, isDone) {
  return steps.filter((step) => isDone(step.id)).at(-1)?.id ?? null;
}
