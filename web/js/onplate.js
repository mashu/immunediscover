// Where the reads of one sequence lie on the plate.
//
// A sequence can stand in a well because the donor carries it, because
// it formed there while the fragments were amplified, or because reads of
// another well were given to this one. Reads change wells in two ways.
// The wells of a plate are told apart by a forward and a reverse index; a
// read that carries one index of its own well and one of another well is
// given to the well with that pair of indices, if the sheet has one. And
// liquid can pass between wells that lie beside each other.
//
// So for every well with the sequence, the wells are looked for that
// hold much more of it and are tied to it: by the same forward index, by
// the same reverse index, or by lying beside it.

/** A well holds "much more" of a sequence with this many times the reads. */
export const MUCH_MORE = 10;

const BASES = /^[ACGTN]+$/;

/**
 * In how many bases two indices differ: 0 for the same index, null where
 * it cannot be said (an index is missing, is a pattern and not plain
 * bases, or the two are of different lengths).
 */
export function indexDistance(a, b) {
  if (!a || !b) return null;
  if (a === b) return 0;
  if (!BASES.test(a) || !BASES.test(b) || a.length !== b.length) return null;
  let differences = 0;
  for (let at = 0; at < a.length; at++) if (a[at] !== b[at]) differences += 1;
  return differences;
}

/** Whether two wells lie beside each other on one plate, corners included. */
export function beside(a, b) {
  if (a.place.plate !== b.place.plate || a.well === b.well) return false;
  return Math.max(Math.abs(a.place.row - b.place.row), Math.abs(a.place.column - b.place.column)) === 1;
}

/**
 * How well `other` is tied to well `here`: `{ well, sameForward,
 * sameReverse, forward, reverse, beside }`. `forward` and `reverse` are
 * the bases in which the two indices differ (`indexDistance`).
 */
export function tieOf(here, other) {
  const forward = indexDistance(here.forward, other.forward);
  const reverse = indexDistance(here.reverse, other.reverse);
  return { well: other, sameForward: forward === 0, sameReverse: reverse === 0, forward, reverse, beside: beside(here, other) };
}

/** Whether a tie is one along which reads pass: a shared index, or lying beside. */
export const passes = (tie) => tie.sameForward || tie.sameReverse || tie.beside;

/**
 * How the wells of a plate model are told apart: `{ wells, known,
 * forwards, reverses, shared }`. `known` wells have both indices in the
 * model; `forwards` and `reverses` count the different indices among
 * them; `shared` says whether any two wells have an index in common, so
 * that one changed index can turn the pair of one well into the pair of
 * another.
 */
export function designOf(model) {
  const known = [...model.wells.values()].filter((well) => well.forward && well.reverse);
  const forwards = new Set(known.map((well) => well.forward)).size;
  const reverses = new Set(known.map((well) => well.reverse)).size;
  return { wells: model.wells.size, known: known.length, forwards, reverses, shared: forwards < known.length || reverses < known.length };
}

/**
 * A sequence over the plate. `readsIn(well)` gives its reads in a well
 * by the number of the well (null or 0 where it is not reported).
 * `others` names sequences to count beside it, `{ name: readsIn }`: for a
 * sequence that could be two sequences joined, the two.
 *
 * Returns `{ wells, holders, design }`. `wells` are all wells of the
 * model with `reads` of the sequence and `beside` (the reads of the
 * other sequences). `holders` are the wells with the sequence, most
 * reads first, each with
 *
 * - `stronger`: the wells with at least `MUCH_MORE` times its reads;
 * - `ties`: those of them a read can come from (`passes`), most reads first;
 * - `nearest`: where none is tied, the stronger well whose pair of
 *   indices differs from this one in the fewest bases (a `tieOf`), or null;
 * - `kind`: `'most'` when no well holds much more, `'tied'` when one that
 *   does is tied to it, `'apart'` when none is.
 */
export function spreadOf(model, readsIn, others = {}) {
  const wells = [...model.wells.values()].map((well) => ({
    well: well.well,
    place: well.place,
    donor: well.donor,
    forward: well.forward ?? null,
    reverse: well.reverse ?? null,
    reads: readsIn(well.well) ?? 0,
    beside: Object.fromEntries(Object.entries(others).map(([name, reads]) => [name, reads(well.well) ?? 0])),
  }));
  const holders = wells.filter((well) => well.reads > 0).sort((a, b) => b.reads - a.reads || a.well - b.well);
  const changes = (tie) => (tie.forward ?? Infinity) + (tie.reverse ?? Infinity);
  for (const holder of holders) {
    holder.stronger = holders.filter((other) => other.reads >= MUCH_MORE * holder.reads);
    const ties = holder.stronger.map((other) => tieOf(holder, other));
    holder.ties = ties.filter(passes);
    const measured = ties.filter((tie) => Number.isFinite(changes(tie)));
    holder.nearest = holder.ties.length > 0 || measured.length === 0 ? null : measured.reduce((best, tie) => (changes(tie) < changes(best) ? tie : best));
    holder.kind = holder.stronger.length === 0 ? 'most' : holder.ties.length > 0 ? 'tied' : 'apart';
  }
  return { wells, holders, design: designOf(model) };
}
