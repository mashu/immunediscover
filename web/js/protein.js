// What the differences of a new sequence do to the protein.
//
// Nothing is said of one difference alone. The differences are applied
// to the known allele first, and the two sequences are then read codon
// by codon, each from its first base, as the program reads an allele.
// Where the codons of the two differ, the amino acids before and after
// are named. Two differences in one codon are one change. Bases that are
// added or missing shift the reading of all that follows, until other
// bases restore it or the sequence ends. A stop is named only where the
// new sequence has one.

import { aminoAcid } from './regions.js';

/** What a codon with a letter that is no single base is called: the amino acid cannot be told. */
export const UNKNOWN = 'Xaa';

/** The amino acids of the whole codons of a stretch of bases. */
const translated = (bases) => {
  const acids = [];
  for (let at = 0; at + 3 <= bases.length; at += 3) acids.push(aminoAcid(bases.slice(at, at + 3)) ?? UNKNOWN);
  return acids;
};

const bared = (row) => row.replaceAll('-', '').toUpperCase();

/**
 * The changes of the protein that an alignment shows (`laidBeside` of
 * align.js: the known allele above, the new sequence below, and their
 * differences), in their order. Every difference belongs to one change:
 *
 *   differences  the differences that make the change, as their places
 *                in `alignment.differences`
 *   codon        the first codon of the known allele that is read
 *                differently, counted from 1
 *   from, to     the amino acids of the known allele there, and those
 *                of the new sequence in their place
 *   bases        the bases of the two, `[known, new]`
 *   shifted      whether a base that both sequences have is read at
 *                another place of its codon: the reading frame shifts
 *   open         whether the frame is shifted and not restored where the
 *                sequences end: what followed them would be read in
 *                another frame too
 *   stop         the first codon of the new sequence within the change
 *                that is a stop, counted from 1 in the new sequence;
 *                `null` when it has none there
 *
 * A change in the last bases of an allele, where neither sequence has a
 * whole codon, has `from` and `to` empty.
 */
export function proteinChanges(alignment) {
  const { reference: top, other: bottom, differences } = alignment;
  // The columns within a difference of several bases: no change ends in the middle of one.
  const within = new Set();
  for (const difference of differences) {
    for (let column = difference.column + 1; column < difference.column + difference.length; column += 1) within.add(column);
  }
  const changes = [];
  // How many bases of each sequence stand before the column; where both
  // last stood at the start of a codon; and whether a base of both was
  // read at another place of its codon since.
  let [knownAt, newAt, taken] = [0, 0, 0];
  let start = { column: 0, known: 0, new: 0 };
  let shifted = false;
  for (let column = 0; column <= top.length; column += 1) {
    const atEnd = column === top.length;
    const inStep = knownAt % 3 === 0 && newAt % 3 === 0 && !within.has(column);
    if (inStep || atEnd) {
      const made = [];
      while (taken < differences.length && differences[taken].column < column) {
        made.push(taken);
        taken += 1;
      }
      if (made.length > 0) {
        const bases = [bared(top.slice(start.column, column)), bared(bottom.slice(start.column, column))];
        const to = translated(bases[1]);
        const stop = to.indexOf('stop');
        changes.push({
          differences: made,
          codon: start.known / 3 + 1,
          from: translated(bases[0]),
          to,
          bases,
          shifted,
          open: atEnd && shifted && (knownAt - newAt) % 3 !== 0,
          stop: stop < 0 ? null : start.new / 3 + 1 + stop,
        });
      }
      start = { column, known: knownAt, new: newAt };
      shifted = false;
    }
    if (atEnd) break;
    const [hasKnown, hasNew] = [top[column] !== '-', bottom[column] !== '-'];
    if (hasKnown && hasNew && (knownAt - newAt) % 3 !== 0) shifted = true;
    if (hasKnown) knownAt += 1;
    if (hasNew) newAt += 1;
  }
  return changes;
}

// More amino acids than this are counted, not named.
const NAMED = 8;
const counted = (count) => (count === 1 ? 'one amino acid' : `${count} amino acids`);
const said = (acids) => {
  if (acids.length > NAMED) return counted(acids.length);
  return acids.length === 1 && acids[0] === 'stop' ? 'a stop' : acids.join('-');
};
const are = (acids) => (acids.length === 1 ? 'is' : 'are');

/**
 * A change of the protein in words: `{ text, codons }`. `codons` are the
 * codon before and after, for a change of one codon into one, and `null`
 * otherwise.
 */
export function proteinSaid(change) {
  const { from, to, codon } = change;
  if (from.length === 0 && to.length === 0) {
    return { text: 'changes no amino acid: it lies in the last bases, which are no whole codon', codons: null };
  }
  // Where the stop is need not be said of a single codon.
  const stop = change.stop === null || to.length === 1 ? '' : `; codon ${change.stop} of the new sequence is a stop`;
  const becomes = from.length > NAMED || to.length > NAMED
    ? ''
    : `: ${said(from) || 'no amino acid'} becomes ${said(to) || 'no amino acid'}`;
  if (change.open) {
    return { text: `shifts the reading frame from codon ${codon} to the end of the sequence${becomes}${stop}`, codons: null };
  }
  if (change.shifted) {
    const where = from.length <= 1 ? `within codon ${codon}` : `from codon ${codon} to codon ${codon + from.length - 1}, after which it is restored`;
    return { text: `shifts the reading frame ${where}${becomes}${stop}`, codons: null };
  }
  if (from.length === 1 && to.length === 1) {
    const codons = `${change.bases[0]} to ${change.bases[1]}`;
    if (from[0] === UNKNOWN || to[0] === UNKNOWN) return { text: 'is not told: the codon has a letter that is no single base', codons };
    if (from[0] === to[0]) return { text: `${from[0] === 'stop' ? 'the stop' : from[0]} stays`, codons };
    if (to[0] === 'stop') return { text: `${from[0]} becomes a stop`, codons };
    if (from[0] === 'stop') return { text: `the stop becomes ${to[0]}`, codons };
    return { text: `${from[0]} to ${to[0]}`, codons };
  }
  if (to.length === 0) return { text: `${said(from)} ${are(from)} missing`, codons: null };
  if (from.length === 0) {
    const where = codon === 1 ? 'before codon 1' : `after codon ${codon - 1}`;
    return { text: `${said(to)} ${are(to)} added ${where}${stop}`, codons: null };
  }
  const more = to.length - from.length;
  const count = more === 0 ? '' : ` (${counted(Math.abs(more))} ${more > 0 ? 'more' : 'fewer'})`;
  return { text: `${said(from)} ${from.length > NAMED ? 'become' : 'becomes'} ${said(to)}${count}${stop}`, codons: null };
}

/**
 * What stands in the column "Protein" beside every difference of an
 * alignment, in their order: `{ rows, text, codons }` for the first
 * difference of a change, said once for the `rows` differences that make
 * it, and `null` for the others, which that cell covers.
 */
export function proteinCells(alignment) {
  const cells = alignment.differences.map(() => null);
  for (const change of proteinChanges(alignment)) {
    cells[change.differences[0]] = { rows: change.differences.length, ...proteinSaid(change) };
  }
  return cells;
}
