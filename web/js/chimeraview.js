// A sequence that could be two sequences joined, drawn between the two.

import { between } from './chimera.js';
import { h } from './dom.js';
import { th } from './explain.js';

/** "1 base" or "3 bases". */
const bases = (count) => `${count} base${count === 1 ? '' : 's'}`;

/** "base 12" or "bases 12 to 40". */
const stretch = (from, to) => (from === to ? `base ${from}` : `bases ${from} to ${to}`);

/** The sequence as a bar in three parts, with a mark wherever the two differ. */
function bar(join, length, laid) {
  const both = join.firstOfEnd - join.lastOfStart - 1;
  const part = (kind, bases, title) => (bases > 0 ? h('span', { class: `part ${kind}`, style: `flex:${bases} 1 0`, title }) : null);
  return h('div', { class: 'join-bar', role: 'img', 'aria-label': `${stretch(1, join.lastOfStart)} as ${join.start}, ${stretch(join.firstOfEnd, length)} as ${join.end}` },
    part('start', join.lastOfStart, `${stretch(1, join.lastOfStart)}: as ${join.start}`),
    part('both', both, `${stretch(join.lastOfStart + 1, join.firstOfEnd - 1)}: the two are alike here`),
    part('end', length - join.firstOfEnd + 1, `${stretch(join.firstOfEnd, length)}: as ${join.end}`),
    // Where the two differ: there the sequence shows which of them it has.
    (laid?.telling ?? []).map((place) => h('i', {
      class: `mark ${place.like}`, style: `left:${(((place.position - 0.5) / length) * 100).toFixed(3)}%`,
      title: `Base ${place.position}: ${place.start} in ${join.start}, ${place.end} in ${join.end}, ${place.here} here`,
    })));
}

/** The places where the two differ, with the base each has and the base of the sequence. */
function tellingTable(join, laid, name) {
  const SHOWN = 40;
  const base = (value, kind) => h('td', { class: `base ${kind}` }, value);
  return h('table', { class: 'difference-table join-table' },
    h('thead', {}, h('tr', {},
      th('Base', 'The place in the sequence, counted from 1. Only the places where the two sequences differ from each other are listed: everywhere else a base could come from either.'),
      h('th', {}, h('i', { class: 'swatch start', 'aria-hidden': 'true' }), join.start),
      h('th', {}, name),
      h('th', {}, h('i', { class: 'swatch end', 'aria-hidden': 'true' }), join.end),
      h('th', {}, 'It has the base of'))),
    h('tbody', {}, laid.telling.slice(0, SHOWN).map((place) => h('tr', {},
      h('td', {}, place.position),
      base(place.start, place.like === 'start' ? 'start' : ''),
      base(place.here, place.like),
      base(place.end, place.like === 'end' ? 'end' : ''),
      h('td', {}, place.like === 'start' ? join.start : place.like === 'end' ? join.end : 'neither'))),
    laid.telling.length > SHOWN ? h('tr', {}, h('td', { colspan: 5 }, `and ${laid.telling.length - SHOWN} more places`)) : null));
}

/** What the comparison says in words: how far the sequence is from each of the two, and whether any base is of neither. */
function inWords(join, laid) {
  const from = (name, places, where) => (places.length === 0
    ? `It does not differ from ${name}`
    : `It differs from ${name} in ${bases(places.length)}, ${where}`);
  const first = laid.fromStart[0];
  const last = laid.fromEnd[laid.fromEnd.length - 1];
  return [
    `${from(join.start, laid.fromStart, `${laid.fromStart.length === 1 ? '' : 'all '}from base ${first} on`)}. `,
    `${from(join.end, laid.fromEnd, `${laid.fromEnd.length === 1 ? '' : 'all '}up to base ${last}`)}. `,
    laid.neither.length === 0
      ? 'No base is one that neither of the two has at its place: the fit is exact.'
      : `${bases(laid.neither.length)} ${laid.neither.length === 1 ? 'is' : 'are'} in neither of the two (${laid.neither.join(', ')}).`,
  ];
}

/**
 * The section on a sequence that could be two sequences joined, or null
 * when no donor shows it that way. It is folded until its first line is
 * selected. `allele` is `{ name, sequence,
 * carriers, joins }` with `joins` from `joinsOf`; `sequenceOf(name)`
 * gives the bases of a named sequence, from the database or the table.
 */
export function chimeraOf(allele, { sequenceOf }) {
  const [join, ...others] = allele.joins ?? [];
  if (!join) return null;
  const length = allele.sequence.length;
  const [startSequence, endSequence] = [sequenceOf(join.start), sequenceOf(join.end)];
  const laid = between(allele.sequence, startSequence, endSequence);
  const missing = [[join.start, startSequence], [join.end, endSequence]].filter(([, bases]) => !bases).map(([name]) => name);
  const exact = join.firstOfEnd === join.lastOfStart + 1;
  // Folded: one line says what it could be; the rest opens when asked for.
  return h('details', { class: 'comparison chimera' },
    h('summary', {},
      h('strong', {}, 'Could be two sequences joined'),
      h('span', {}, `starts like ${join.start}, ends like ${join.end}`)),
    h('p', { class: 'help' },
      `In ${join.donors} of its ${allele.carriers.size} donor${allele.carriers.size === 1 ? '' : 's'} it starts like ${join.start} and ends like ${join.end}, two sequences of the gene with more reads in that donor. `,
      'Fragments of two alleles are sometimes joined when they are amplified, and the result looks like a new allele. A real allele can look the same; the evidence and the number of donors say which is likelier.'),
    bar(join, length, laid),
    h('ul', { class: 'chart-legend join-legend' },
      h('li', {}, h('i', { class: 'swatch start', 'aria-hidden': 'true' }), `${stretch(1, join.lastOfStart)}: as ${join.start}`),
      exact
        ? h('li', {}, `the join lies between base ${join.lastOfStart} and base ${join.firstOfEnd}`)
        : h('li', {}, h('i', { class: 'swatch both', 'aria-hidden': 'true' }), `${stretch(join.lastOfStart + 1, join.firstOfEnd - 1)}: the two are alike, the join lies here`),
      h('li', {}, h('i', { class: 'swatch end', 'aria-hidden': 'true' }), `${stretch(join.firstOfEnd, length)}: as ${join.end}`),
      laid ? h('li', {}, h('i', { class: 'mark-key', 'aria-hidden': 'true' }), 'a place where the two differ') : null),
    laid
      ? [tellingTable(join, laid, allele.name), h('p', { class: 'help' }, inWords(join, laid))]
      : h('p', { class: 'help' }, missing.length > 0
        ? `The bases of ${missing.join(' and ')} are neither in the database nor in this table, so the sequences cannot be laid beside each other here.`
        : 'The three sequences are not of one length, so they cannot be laid beside each other here.'),
    others.length > 0
      ? h('p', { class: 'help' }, 'In other donors: ', others.map((other, at) => `${at > 0 ? '; ' : ''}starts like ${other.start}, ends like ${other.end}, joined between base ${other.lastOfStart} and base ${other.firstOfEnd} (${other.donors} donor${other.donors === 1 ? '' : 's'})`))
      : null);
}
