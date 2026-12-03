// A sequence that could be two sequences joined, drawn between the two.

import { between, storyOf, verdictOf } from './joinoftwo.js';
import { h, tip } from './dom.js';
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

/** A number of reads, to the precision that matters. */
const about = (value) => (value === null ? '' : value >= 100 ? Math.round(value).toLocaleString('en-US') : value >= 10 ? value.toFixed(0) : value.toFixed(1).replace(/\.0$/, ''));

/** A number of reads to two figures, for what is only a usual value. */
const roughly = (value) => (value >= 100 ? Number(value.toPrecision(2)).toLocaleString('en-US') : about(value));

/** "in 3 donors" or "in 3 of 10 donors". */
const among = (count, all) => (count === all ? `in ${all === 1 ? 'its donor' : `all ${all} donors`}` : `in ${count} of ${all} donors`);

/** In a few words, what the reads say over the donors. */
function verdict(join) {
  const said = verdictOf(join);
  const all = join.reads.length;
  if (said.unsaid === all) return null;
  const parts = [];
  if (said.join > 0) parts.push(`the reads are those of a join ${among(said.join, all)}`);
  if (said.allele > 0) parts.push(`those of an allele ${among(said.allele, all)}`);
  if (said.open > 0) parts.push(`${said.join + said.allele > 0 ? 'undecided' : 'the reads do not decide'} ${among(said.open, all)}`);
  // The donors in which it cannot be a join say most about the sequence.
  if (join.asAllele > 0) parts.push(`held as an allele by ${join.asAllele} other donor${join.asAllele === 1 ? '' : 's'}`);
  return parts.join(', ');
}

/** An amount as a share of one copy: "0.5% of a copy", "1.2 copies". */
function share(copies) {
  if (copies === null) return '';
  if (copies >= 0.95) return copies < 1.05 ? 'one copy' : `${copies >= 10 ? copies.toFixed(0) : copies.toFixed(1)} copies`;
  const percent = copies * 100;
  return `${percent >= 10 ? percent.toFixed(0) : percent >= 1 ? percent.toFixed(1) : percent.toPrecision(1)}% of a copy`;
}

/** "6" or "6 to 21". */
const span = (pair) => (pair === null ? '' : pair[0] === pair[1] ? about(pair[0]) : `${about(pair[0])} to ${about(pair[1])}`);

/** "one copy", or "30% of a copy to one copy". */
const fromTo = (low, high) => (low === high ? low : `${low} to ${high}`);

/** "1 donor" or "3 donors". */
const donorsCount = (count) => `${count} donor${count === 1 ? '' : 's'}`;

/**
 * How far the sequence is from the two it could be joined from. Alleles
 * of one gene differ in few places, so a join of two of them is always
 * close to both; how close says how much the bases alone can tell.
 */
function apartFrom(join, laid) {
  if (!laid) return null;
  const [fromStart, fromEnd] = [laid.fromStart.length, laid.fromEnd.length];
  const nearest = Math.min(fromStart, fromEnd);
  const near = fromStart <= fromEnd ? join.start : join.end;
  return h('li', {}, h('b', {}, 'How far it is from the two. '),
    `${bases(fromStart)} from ${join.start}, ${bases(fromEnd)} from ${join.end}; the two differ from each other in ${bases(laid.telling.length)}. `,
    nearest <= 2
      ? `${nearest === 1 ? 'One changed base' : 'Two changed bases'} in ${near} give${nearest === 1 ? 's' : ''} exactly this sequence, so by its bases it is as much a near variant of ${near} as a join. Alleles of one gene share the few places in which they differ; an allele that has the bases of one up to a point and of another from there on is nothing unusual. Here the bases decide nothing, and the reads have to.`
      : `Of those ${laid.telling.length} places it has the base of ${join.start} at ${fromEnd} and that of ${join.end} at ${fromStart}, each side without exception. Single changed bases rarely add up to that: it is either a join made while the fragments were amplified or a recombinant of the two that the donor carries, and the bases cannot tell these apart. The reads can.`);
}

/** What it all says, in a few sentences, with the conclusion first. */
function conclusion(join, story, length, laid) {
  const said = verdictOf(join);
  const seen = story.donors.length;
  const stretch = join.firstOfEnd - join.lastOfStart;
  const held = story.standing.filter((donor) => donor.copies !== null && donor.copies >= 0.25);
  const lead = said.join === seen ? 'In the donors with both sequences it behaves as a join does.'
    : said.allele === seen ? 'It holds the reads of an allele, also where both sequences are there.'
      : said.join > 0 && said.allele > 0 ? 'A join in some donors, an allele in others.'
        : 'The reads do not decide whether it is a join.';
  return [
    h('p', { class: 'join-lead' }, h('strong', {}, lead), held.length > 0 ? h('strong', {}, ` In ${donorsCount(held.length)} it is an allele.`) : null),
    h('ul', { class: 'join-points' },
      apartFrom(join, laid),
      h('li', {}, h('b', {}, 'Where it turns up. '),
        `${donorsCount(story.withBoth)} of this plate ${story.withBoth === 1 ? 'has' : 'have'} both ${join.start} and ${join.end}; it is seen in ${seen} of them. `,
        'The same join in many donors is what is expected of a join, not a coincidence. It is made anew in every well that holds both sequences, and which base it falls on does not matter: ',
        laid && laid.telling.length > 1
          ? `the two differ at ${laid.telling.length} places only, so joining them in this order can give no more than ${laid.telling.length - 1} different sequences, and every join within the ${stretch} of ${length} bases between two of those places gives exactly this one. `
          : `every join within the ${stretch} of ${length} bases where the two are alike gives exactly this sequence. `,
        'An allele would not follow the two around.'),
      h('li', {}, h('b', {}, 'How much there is of it. '),
        `${span(story.reads)} reads in a donor${story.copies !== null ? `, about ${share(story.copies)}` : ''}. `,
        story.ifJoined ? `A join of the two is expected to give ${span(story.ifJoined)} reads there; an allele holds a whole copy, a hundred times more or so.` : null),
      h('li', {}, h('b', {}, 'Without the two. '),
        held.length > 0
          ? `In ${donorsCount(held.length)} it holds ${fromTo(share(Math.min(...held.map((d) => d.copies))), share(Math.max(...held.map((d) => d.copies))))} where it cannot be a join of the two: one of them is missing there, or has no more reads than it. That is an allele, so the sequence exists as one; its few reads in the other donors are still joins.`
          : 'No donor holds a copy-like amount of it where it cannot be a join of the two. Nothing shows that it exists as an allele.')),
  ];
}

/**
 * Where the reads sit: every donor as a dot on a scale of copies, with
 * what a join of the two would give and what an allele holds.
 */
function amounts(join, story) {
  const withBoth = story.donors.filter((donor) => donor.copies !== null);
  const alone = story.standing.filter((donor) => donor.copies !== null);
  if (withBoth.length + alone.length === 0) return null;
  const expected = story.donors.map((donor) => donor.joinCopies).filter((value) => value !== null && value > 0);
  // Reads of one copy in a usual donor of these, to say amounts in reads too.
  const perCopy = [...story.donors.map((donor) => donor.ifAllele), ...alone.map((donor) => (donor.reads !== null && donor.copies ? donor.reads / donor.copies : null))]
    .filter((value) => value !== null).sort((a, b) => a - b);
  const usualCopy = perCopy.length > 0 ? perCopy[Math.floor(perCopy.length / 2)] : null;
  const readsOfLane = (donors) => {
    const reads = donors.map((donor) => donor.reads).filter((value) => value !== null);
    return reads.length === 0 ? '' : `${span([Math.min(...reads), Math.max(...reads)])} reads`;
  };
  const all = [...withBoth.map((d) => d.copies), ...alone.map((d) => d.copies), ...expected].filter((value) => value > 0);
  const low = Math.max(-5, Math.floor(Math.log10(Math.min(...all, 0.01)) - 0.2));
  const high = Math.log10(Math.max(4, ...all) * 1.3);
  const [width, left, right] = [860, 232, 24];
  const lanes = [{ label: `${donorsCount(withBoth.length)} with both sequences`, donors: withBoth, kind: 'both' }];
  if (alone.length > 0) lanes.push({ label: `${donorsCount(alone.length)} where it cannot be a join`, donors: alone, kind: 'alone' });
  const [top, lane] = [44, 40];
  const bottom = top + lanes.length * lane;
  const x = (copies) => left + ((Math.log10(Math.max(copies, 10 ** low)) - low) / (high - low)) * (width - left - right);
  const marks = [];
  // What a join of the two gives in these donors, to within a factor of two.
  if (expected.length > 0) {
    const [from, to] = [x(Math.min(...expected) / 2), x(Math.max(...expected) * 2)];
    marks.push(tip.on(h('rect', { class: 'join-band', x: from, y: top - 4, width: Math.max(to - from, 4), height: lane - 4, rx: 5 }), () => [
      h('strong', {}, 'What a join gives'),
      h('span', {}, `Between ${share(Math.min(...expected))} and ${share(Math.max(...expected))} is expected of a join of ${join.start} and ${join.end} in these donors, from the reads the two have there; the band is twice as wide either way.`),
    ]));
    marks.push(h('text', { class: 'join-note', x: (from + to) / 2, y: top - 12, 'text-anchor': 'middle' }, `what a join gives${story.ifJoined ? `: ${span(story.ifJoined)} reads` : ''}`));
  }
  // One copy and two: what an allele holds.
  for (const copies of [1, 2]) marks.push(h('line', { class: 'copy-line', x1: x(copies), x2: x(copies), y1: top - 6, y2: bottom - 2 }));
  marks.push(h('text', { class: 'join-note', x: width - right, y: top - 12, 'text-anchor': 'end' }, `what an allele holds${usualCopy ? `: about ${roughly(usualCopy)} reads a copy` : ''}`));
  // The scale: a share of one copy of the gene in the donor.
  for (let power = low; power <= Math.floor(high); power++) {
    const at = x(10 ** power);
    marks.push(h('line', { class: 'grid', x1: at, x2: at, y1: bottom - 2, y2: bottom + 4 }));
    marks.push(h('text', { class: 'position', x: at, y: bottom + 18, 'text-anchor': 'middle' }, power >= 0 ? `${10 ** power} cop${power === 0 ? 'y' : 'ies'}` : `${(10 ** (power + 2)).toPrecision(1) * 1}%`));
    if (usualCopy) marks.push(h('text', { class: 'reads-tick', x: at, y: bottom + 34, 'text-anchor': 'middle' }, `${roughly(Number((usualCopy * 10 ** power).toPrecision(2)))} read${usualCopy * 10 ** power < 1.5 ? '' : 's'}`));
  }
  marks.push(h('line', { class: 'axis', x1: left, x2: width - right, y1: bottom - 2, y2: bottom - 2 }));
  lanes.forEach((row, index) => {
    const middle = top + index * lane + lane / 2 - 2;
    marks.push(h('text', { class: 'lane', x: left - 14, y: middle + 4, 'text-anchor': 'end' }, row.label));
    // The reads of the donors of the lane, beside its dots.
    const places = row.donors.map((donor) => x(donor.copies));
    const [first, last] = [Math.min(...places), Math.max(...places)];
    const rightward = last + 150 < width - right;
    marks.push(h('text', { class: 'lane-reads', x: rightward ? last + 14 : first - 14, y: middle + 4, 'text-anchor': rightward ? 'start' : 'end' }, readsOfLane(row.donors)));
    row.donors.forEach((donor, at) => {
      // Dots that fall on each other are spread a little, by turns.
      const dot = h('circle', { class: `donor ${row.kind}`, cx: x(donor.copies), cy: middle + ((at % 5) - 2) * 3.2, r: 5, tabindex: 0 });
      marks.push(tip.on(dot, () => [
        h('strong', {}, donor.donor),
        h('span', {}, `${about(donor.reads)} reads of it: ${share(donor.copies)}`),
        h('span', {}, `${join.start}: ${donor.startReads === null ? 'not reported here' : `${about(donor.startReads)} reads`}`),
        h('span', {}, `${join.end}: ${donor.endReads === null ? 'not reported here' : `${about(donor.endReads)} reads`}`),
        row.kind === 'both' && donor.ifJoined !== null ? h('span', {}, `A join would give about ${about(donor.ifJoined)} reads`) : null,
      ]));
    });
  });
  return h('div', { class: 'model-scroll', tabindex: 0, role: 'region', 'aria-label': 'The amount of the sequence in every donor' },
    h('svg', { class: 'join-amounts', viewBox: `0 0 ${width} ${bottom + (usualCopy ? 62 : 44)}`, style: 'min-width:620px', role: 'img', 'aria-label': `The amount of the sequence in every donor, as a share of one copy: ${withBoth.length} donors with both sequences${alone.length > 0 ? `, ${alone.length} where it cannot be a join` : ''}.` },
      marks,
      h('text', { class: 'position', x: (left + width - right) / 2, y: bottom + (usualCopy ? 56 : 38), 'text-anchor': 'middle' }, usualCopy
        ? 'amount in the donor: share of one copy of the gene, and reads in a usual donor of these'
        : 'amount in the donor, as a share of one copy of the gene')));
}

/** The numbers behind the picture, donor by donor. */
function readsTable(join, story) {
  const says = { join: 'a join', allele: 'an allele', open: 'undecided' };
  const reads = (value) => (value === null ? h('td', { class: 'absent' }, 'not reported') : h('td', {}, about(value)));
  // The expectation the reads lie nearer to is the one to look at.
  const nearer = (donor, which) => (donor.says === which ? 'near' : '');
  return h('table', { class: 'difference-table join-table' },
    h('thead', {}, h('tr', {},
      th('Donor', 'The donors in which the sequence could be a join of the two. Those in which it looks most like an allele come first.'),
      th(join.start, 'Reads of the sequence it starts like, in this donor.'),
      th(join.end, 'Reads of the sequence it ends like, in this donor.'),
      th('This sequence', 'Reads of the sequence in the donor.'),
      th('A join would give', 'Reads a join of the two would be expected to give in this donor. The more reads both sequences have there, the more joins; with little of either there is little to join. Only joins within the stretch where the two are alike give this sequence. The rate is learned from the joins of the whole plate.'),
      th('An allele would hold', 'Reads one copy of the gene gives in this donor: what an allele on one chromosome would hold.'),
      th('Log-odds', 'How many times likelier the reads are for a join than for an allele, as a power of ten: 3 is a thousand times likelier a join, -3 a thousand times likelier an allele. 0 also where neither explains the reads: more than a join of the two gives, fewer than an allele holds. Not given beyond 9.'),
      h('th', {}, 'The reads are those of'))),
    h('tbody', {}, story.donors.map((donor) => h('tr', {},
      h('td', {}, donor.donor),
      reads(donor.startReads),
      reads(donor.endReads),
      h('td', { class: 'here' }, donor.reads ?? ''),
      h('td', { class: nearer(donor, 'join') }, about(donor.ifJoined)),
      h('td', { class: nearer(donor, 'allele') }, about(donor.ifAllele)),
      h('td', {}, donor.logOdds === null ? '' : donor.logOdds.toFixed(1)),
      h('td', {}, donor.says ? says[donor.says] : 'too few reads of the gene to say'))),
    story.standing.map((donor) => h('tr', { class: 'standing' },
      h('td', {}, donor.donor),
      reads(donor.startReads),
      reads(donor.endReads),
      h('td', { class: 'here' }, donor.reads ?? ''),
      h('td', {}, donor.startReads === null || donor.endReads === null ? 'one of the two is missing' : 'it has no fewer reads than the two'),
      h('td', { class: donor.copies !== null && donor.copies >= 0.25 ? 'near' : '' }, donor.reads !== null && donor.copies ? about(donor.reads / donor.copies) : ''),
      h('td', {}, ''),
      h('td', {}, donor.copies !== null && donor.copies >= 0.25 ? 'an allele' : 'neither')))));
}

/**
 * The section on a sequence that could be two sequences joined, or null
 * when no donor shows it that way. It is folded until its first line is
 * selected. `allele` is `{ name, sequence,
 * carriers, joins, rows }` with `joins` from `joinsOf`; `sequenceOf(name)`
 * gives the bases of a named sequence, from the database or the table,
 * `readsIn(name, donor)` its reads in a donor and `donorsWith(name)` the
 * donors it is reported in.
 */
export function joinSection(allele, { sequenceOf, readsIn, donorsWith }) {
  const [join, ...others] = allele.joins ?? [];
  if (!join) return null;
  const length = allele.sequence.length;
  const story = storyOf(join, { rows: allele.rows, readsIn, donorsWith });
  const [startSequence, endSequence] = [sequenceOf(join.start), sequenceOf(join.end)];
  const laid = between(allele.sequence, startSequence, endSequence);
  const missing = [[join.start, startSequence], [join.end, endSequence]].filter(([, bases]) => !bases).map(([name]) => name);
  const exact = join.firstOfEnd === join.lastOfStart + 1;
  // Folded: one line says what it could be; the rest opens when asked for.
  return h('details', { class: 'comparison folded join-of-two' },
    h('summary', {},
      h('strong', {}, 'Could be two sequences joined'),
      h('span', {}, `starts like ${join.start}${laid ? ` (${bases(laid.fromStart.length)} from it)` : ''}, ends like ${join.end}${laid ? ` (${bases(laid.fromEnd.length)} from it)` : ''}${verdict(join) ? `; ${verdict(join)}` : ''}`)),
    conclusion(join, story, length, laid),
    amounts(join, story),
    h('ul', { class: 'chart-legend join-legend' },
      h('li', {}, h('i', { class: 'dot-key both', 'aria-hidden': 'true' }), 'a donor with both sequences'),
      story.standing.length > 0 ? h('li', {}, h('i', { class: 'dot-key alone', 'aria-hidden': 'true' }), 'a donor in which it cannot be a join of the two') : null,
      h('li', {}, 'Point at a dot for the donor and its reads.')),
    h('details', { class: 'whole' },
      h('summary', {}, 'The numbers, donor by donor'),
      readsTable(join, story)),
    h('h5', {}, 'Which bases are whose'),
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
