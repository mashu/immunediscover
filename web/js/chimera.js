// A sequence that starts like one sequence and ends like another.
//
// `discover alleles` and `discover dgenes` look, in every donor, at the
// sequences of the same gene with more reads. A sequence that is the
// beginning of one of them joined to the end of another is given the
// relation "chimera", with the two sequences and the place of the join
// (columns chimera_start, chimera_end, chimera_join). Here those columns
// are read and the three sequences laid beside each other.

/**
 * The join a row of a result table tells of, or null:
 * `{ start, end, lastOfStart, firstOfEnd }`. Bases 1 to `lastOfStart`
 * fit the sequence named `start` alone, bases from `firstOfEnd` on the
 * sequence named `end` alone; the bases between the two fit both.
 */
export function joinOf(row) {
  const places = /^(\d+)-(\d+)$/.exec(row.chimera_join ?? '');
  if (!places || !row.chimera_start || !row.chimera_end) return null;
  return { start: row.chimera_start, end: row.chimera_end, lastOfStart: Number(places[1]), firstOfEnd: Number(places[2]) };
}

/**
 * The joins of a sequence over the donors it was found in, the one in
 * most donors first: `[{ ...join, donors }]`. `rows` are its rows of the
 * result table.
 */
export function joinsOf(rows) {
  const joins = new Map();
  for (const row of rows) {
    const join = joinOf(row);
    if (!join) continue;
    const key = `${join.start} ${join.end} ${join.lastOfStart} ${join.firstOfEnd}`;
    if (!joins.has(key)) joins.set(key, { ...join, donors: 0 });
    joins.get(key).donors += 1;
  }
  return [...joins.values()].sort((a, b) => b.donors - a.donors);
}

/**
 * A sequence between the two it could be joined from. Returns null
 * unless the three are of one length. Otherwise:
 *
 * - `length`: their length;
 * - `telling`: the places where the two differ from each other,
 *   `[{ position, start, end, here, like }]` with `like` one of
 *   `'start'`, `'end'`, `'neither'`: only there can a base be told to
 *   come from one of them;
 * - `fromStart`, `fromEnd`: the places where the sequence differs from
 *   the one and from the other (positions counted from 1);
 * - `neither`: the places where it has a base of neither.
 */
export function between(sequence, startSequence, endSequence) {
  if (!sequence || !startSequence || !endSequence) return null;
  if (sequence.length !== startSequence.length || sequence.length !== endSequence.length) return null;
  const telling = [];
  const [fromStart, fromEnd, neither] = [[], [], []];
  for (let at = 0; at < sequence.length; at++) {
    const [here, start, end] = [sequence[at], startSequence[at], endSequence[at]];
    if (here !== start) fromStart.push(at + 1);
    if (here !== end) fromEnd.push(at + 1);
    if (here !== start && here !== end) neither.push(at + 1);
    if (start !== end) telling.push({ position: at + 1, start, end, here, like: here === start ? 'start' : here === end ? 'end' : 'neither' });
  }
  return { length: sequence.length, telling, fromStart, fromEnd, neither };
}
