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
// For every well with a sequence, `analyze chimera --indices` looks for
// the wells that hold much more of it and are tied to it: by the same
// forward index, by the same reverse index, or by lying beside it. It
// writes what it finds into four columns of its table:
//
//   plate_wells                    wells of the plate with the sequence
//   plate_wells_with_more          wells with at least ten times its reads
//   plate_reads_could_come_from    those of them that are tied to the
//                                  well, most reads first: `12:forward`,
//                                  `25:beside`, `30:forward+reverse+beside`
//   plate_nearest_well_with_more   where none is tied, the one whose two
//                                  indices are most like those of the
//                                  well: `17:3:2`, the well and the bases
//                                  in which its forward and its reverse
//                                  index differ
//
// Here those columns are read, and the plate is laid out.

/** The wells a read can have come from, as a cell of `plate_reads_could_come_from` has them: `[{ well, sameForward, sameReverse, beside }]`, `well` a number. */
export function tiesRead(cell) {
  return (cell ?? '').split(';').filter((part) => part !== '').map((part) => {
    const [well, how = ''] = part.split(':');
    const ways = how.split('+');
    return { well: Number(well), sameForward: ways.includes('forward'), sameReverse: ways.includes('reverse'), beside: ways.includes('beside') };
  }).filter((tie) => Number.isInteger(tie.well));
}

/** The nearest well with much more, as a cell of `plate_nearest_well_with_more` has it: `{ well, forward, reverse }` (bases in which the two indices differ), or null. */
export function nearestRead(cell) {
  if (!cell) return null;
  const [well, forward, reverse] = cell.split(':').map(Number);
  return { well, forward, reverse };
}

/** Whether two wells lie beside each other on one plate, corners included. */
export function beside(a, b) {
  if (a.place.plate !== b.place.plate || a.well === b.well) return false;
  return Math.max(Math.abs(a.place.row - b.place.row), Math.abs(a.place.column - b.place.column)) === 1;
}

/**
 * How a well stands to the selected one, for marking it on the plate:
 * `{ well, sameForward, sameReverse, beside }`. The indices are those of
 * the sheet, compared as they are written.
 */
export function tieOf(here, other) {
  const same = (a, b) => Boolean(a) && a === b;
  return { well: other, sameForward: same(here.forward, other.forward), sameReverse: same(here.reverse, other.reverse), beside: beside(here, other) };
}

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
 * by the number of the well (null or 0 where it is not reported), and
 * `saidOf(well)` what the table says of it there: `{ withMore, cameFrom,
 * nearest }`, the cells of the three columns (undefined when the table
 * does not have them). `others` names sequences to count beside it,
 * `{ name: readsIn }`: for a sequence that could be two sequences joined,
 * the two.
 *
 * Returns `{ wells, holders, design, said }`. `wells` are all wells of
 * the model with `reads` of the sequence and `beside` (the reads of the
 * other sequences). `said` is false when the table does not say where
 * reads could have come from. `holders` are the wells with the sequence,
 * most reads first, each with
 *
 * - `ties`: the wells with much more of it that a read can come from;
 * - `nearest`: where none is tied, the well with much more whose pair of
 *   indices is most like this one's, or null;
 * - `kind`: `'most'` when no well holds much more, `'tied'` when one that
 *   does is tied to it, `'apart'` when none is; null when `said` is false.
 */
export function spreadOf(model, readsIn, others = {}, saidOf = () => undefined) {
  const wells = [...model.wells.values()].map((well) => ({
    well: well.well,
    place: well.place,
    donor: well.donor,
    forward: well.forward ?? null,
    reverse: well.reverse ?? null,
    reads: readsIn(well.well) ?? 0,
    beside: Object.fromEntries(Object.entries(others).map(([name, reads]) => [name, reads(well.well) ?? 0])),
  }));
  const byNumber = new Map(wells.map((well) => [well.well, well]));
  const onPlate = (tie) => (tie && byNumber.has(tie.well) ? { ...tie, well: byNumber.get(tie.well) } : null);
  const holders = wells.filter((well) => well.reads > 0).sort((a, b) => b.reads - a.reads || a.well - b.well);
  let said = holders.length > 0;
  for (const holder of holders) {
    const cells = saidOf(holder.well);
    if (!cells || cells.withMore === undefined || cells.withMore === null) {
      said = false;
      Object.assign(holder, { ties: [], nearest: null, kind: null });
      continue;
    }
    holder.ties = tiesRead(cells.cameFrom).map(onPlate).filter(Boolean);
    holder.nearest = onPlate(nearestRead(cells.nearest));
    holder.kind = Number(cells.withMore) === 0 ? 'most' : holder.ties.length > 0 ? 'tied' : 'apart';
  }
  return { wells, holders, design: designOf(model), said };
}
