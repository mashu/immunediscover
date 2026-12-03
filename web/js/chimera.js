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

/** A number of a table cell, or null. */
const numberOf = (text) => (text === undefined || text === null || text === '' || Number.isNaN(Number(text)) ? null : Number(text));

/** From this many times likelier on (as a power of ten) the reads are said to be those of a join, or of an allele. */
export const DECIDED = 2;

/**
 * What the reads of one donor say of a join: `{ donor, reads, ifJoined,
 * ifAllele, logOdds, says }`. `ifJoined` is what a join of the two is
 * expected to give there, `ifAllele` what one copy of the gene gives
 * (the reads over the copies they amount to), `logOdds` how many times
 * likelier the reads are for a join than for an allele, as a power of
 * ten, and `says` one of `'join'`, `'allele'`, `'open'` or null where
 * the donor has too few reads of the gene to say.
 */
export function readsOf(row) {
  const [reads, copies, logOdds] = [numberOf(row.count), numberOf(row.copies), numberOf(row.chimera_log_odds)];
  return {
    donor: row.case,
    reads,
    ifJoined: numberOf(row.chimera_expected_count),
    ifAllele: reads !== null && copies ? reads / copies : null,
    logOdds,
    says: logOdds === null ? null : logOdds >= DECIDED ? 'join' : logOdds <= -DECIDED ? 'allele' : 'open',
  };
}

/**
 * The joins of a sequence over the donors it was found in, the one in
 * most donors first: `[{ ...join, donors, reads, asAllele }]`. `reads`
 * holds what the reads of every such donor say (`readsOf`), the donors
 * in which it looks most like an allele first; `asAllele` is the number
 * of donors that hold the sequence as an allele without its being a
 * possible join there. `rows` are its rows of the result table.
 */
export function joinsOf(rows) {
  const joins = new Map();
  for (const row of rows) {
    const join = joinOf(row);
    if (!join) continue;
    const key = `${join.start} ${join.end} ${join.lastOfStart} ${join.firstOfEnd}`;
    if (!joins.has(key)) joins.set(key, { ...join, donors: 0, reads: [], asAllele: 0 });
    const entry = joins.get(key);
    entry.donors += 1;
    entry.reads.push(readsOf(row));
    entry.asAllele = Math.max(entry.asAllele, numberOf(row.carriers_not_chimera) ?? 0);
  }
  for (const entry of joins.values()) entry.reads.sort((a, b) => (a.logOdds ?? 0) - (b.logOdds ?? 0));
  return [...joins.values()].sort((a, b) => b.donors - a.donors);
}

/** The middle of a list of numbers, or null. */
function middle(values) {
  const sorted = values.filter((value) => value !== null && !Number.isNaN(value)).sort((a, b) => a - b);
  if (sorted.length === 0) return null;
  const half = Math.floor(sorted.length / 2);
  return sorted.length % 2 ? sorted[half] : (sorted[half - 1] + sorted[half]) / 2;
}

/** The lowest and the highest of a list of numbers, or null. */
function range(values) {
  const known = values.filter((value) => value !== null && !Number.isNaN(value));
  return known.length === 0 ? null : [Math.min(...known), Math.max(...known)];
}

/**
 * A join over the plate, for what is said and drawn of it.
 *
 * `join` is one of `joinsOf`; `rows` are all rows of the sequence;
 * `readsIn(name, donor)` gives the reads of a named sequence in a donor
 * (null where the table has none) and `donorsWith(name)` the donors the
 * table reports it in.
 *
 * - `donors`: the donors in which it could be a join, with the reads of
 *   the two sequences there (`startReads`, `endReads`), the amount it
 *   holds as a share of one copy (`copies`) and the amount a join would
 *   give (`joinCopies`);
 * - `withBoth`: donors of the plate that have both sequences, whether or
 *   not the sequence was seen in them;
 * - `standing`: the donors that have the sequence where it is not a
 *   possible join, `[{ donor, reads, copies, startReads, endReads }]`;
 * - `reads`, `ifJoined`: lowest and highest over `donors`; `copies`:
 *   their middle.
 */
export function storyOf(join, { rows, readsIn, donorsWith }) {
  const donors = join.reads.map((donor) => ({
    ...donor,
    startReads: readsIn(join.start, donor.donor),
    endReads: readsIn(join.end, donor.donor),
    copies: donor.reads !== null && donor.ifAllele ? donor.reads / donor.ifAllele : null,
    joinCopies: donor.ifJoined !== null && donor.ifAllele ? donor.ifJoined / donor.ifAllele : null,
  }));
  const joined = new Set(donors.map((donor) => donor.donor));
  const [first, second] = [donorsWith(join.start), donorsWith(join.end)];
  const both = new Set([...first].filter((donor) => second.has(donor)));
  for (const donor of joined) both.add(donor);
  const standing = rows.filter((row) => !joinOf(row) && !joined.has(row.case)).map((row) => ({
    donor: row.case,
    reads: numberOf(row.count),
    copies: numberOf(row.copies),
    startReads: readsIn(join.start, row.case),
    endReads: readsIn(join.end, row.case),
  }));
  return {
    donors,
    withBoth: both.size,
    standing,
    reads: range(donors.map((donor) => donor.reads)),
    ifJoined: range(donors.map((donor) => donor.ifJoined)),
    copies: middle(donors.map((donor) => donor.copies)),
  };
}

/** In how many donors the reads say what: `{ join, allele, open, unsaid }`. */
export function verdictOf(join) {
  const said = { join: 0, allele: 0, open: 0, unsaid: 0 };
  for (const donor of join.reads) said[donor.says ?? 'unsaid'] += 1;
  return said;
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
