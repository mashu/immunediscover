// Where a sequence lies on the plate: its reads in every well, the two
// indices of the wells, and which wells are tied to which.

import { h, fill, tip } from './dom.js';
import { explained, th } from './explain.js';
import { MUCH_MORE, spreadOf, tieOf } from './onplate.js';
import { COLUMNS, ROWS } from './platemodel.js';
import { shade } from './plateview.js';
import { withThousands } from './tables.js';

const PITCH = 46;
const RADIUS = 18;
const LEFT = 44;
const TOP = 40;

/** "1 well" or "3 wells". */
const wellsCount = (count) => `${count} well${count === 1 ? '' : 's'}`;
const readsCount = (count) => `${withThousands(count)} read${count === 1 ? '' : 's'}`;

/** Reads as they fit into a well: 940, 1.2k, 38k. */
const short = (reads) => (reads < 1000 ? String(reads) : reads < 10000 ? `${(reads / 1000).toFixed(1)}k` : `${Math.round(reads / 1000)}k`);

/** Whether a colour `#rrggbb` is dark enough for light text on it. */
function isDark(colour) {
  const [r, g, b] = [1, 3, 5].map((at) => parseInt(colour.slice(at, at + 2), 16) / 255);
  return 0.2126 * r + 0.7152 * g + 0.0722 * b < 0.42;
}

/** A list of names, the first few written out. */
function some(names, shown = 6) {
  return names.length <= shown ? names.join(', ') : `${names.slice(0, shown).join(', ')} and ${names.length - shown} more`;
}

/** How a tie reads: "same forward index, beside it". */
function tieWords(tie) {
  const parts = [];
  if (tie.sameForward && tie.sameReverse) parts.push('the same two indices');
  else if (tie.sameForward) parts.push('same forward index');
  else if (tie.sameReverse) parts.push('same reverse index');
  if (tie.beside) parts.push('beside it');
  return parts.join(', ');
}

/** In how many bases the indices of two wells differ, in words. */
function apartWords(tie) {
  const of = (count, which) => (count === null ? `${which} indices cannot be compared` : `${which} indices differ in ${count} base${count === 1 ? '' : 's'}`);
  return `${of(tie.forward, 'forward')}, ${of(tie.reverse, 'reverse')}`;
}

/** How the wells of the plate are told apart, and what that means for a read with one index of another well. */
function designWords(design) {
  if (design.known === 0) {
    return 'The indices of the wells are not known to the page. Choose the index sheet of the plate in the step “Split reads into donors” and they are shown here, with the wells that share one.';
  }
  const counted = `${design.forwards} forward and ${design.reverses} reverse ${design.reverses === 1 ? 'index' : 'indices'} for ${wellsCount(design.known)}`;
  if (!design.shared) {
    return `Every well has a forward and a reverse index of its own (${counted}). A read with one index of its well and one of another well fits no row of the sheet and is given to no donor; to be counted in another well, both of its indices must have changed.`;
  }
  return `Wells share indices (${counted}). A read with the forward index of one well and the reverse index of another is given to the well that has this pair, so reads pass between wells that share an index.`;
}

/**
 * The section on where a sequence lies on the plate, or null when the
 * wells of its donors are not known. It is folded until its first line
 * is selected.
 *
 * `allele` is `{ name }`; `model` the plate model; `readsIn(name, well)`
 * the reads of a named sequence in a well (by its number); `join` one of
 * `joinsOf` when the sequence could be two sequences joined; `expected`
 * what a join is expected to give in a well, by its number, and `says`
 * what the reads of the well say of it (`'join'`, `'allele'`, `'open'`,
 * or null where it cannot be a join of the two).
 */
export function onPlate(allele, { model, readsIn, join = null, expected = () => null, says = () => null }) {
  if (!model || model.wells.size === 0) return null;
  const parents = join ? [join.start, join.end] : [];
  const spread = spreadOf(model, (well) => readsIn(allele.name, well), Object.fromEntries(parents.map((name) => [name, (well) => readsIn(name, well)])));
  const { holders, wells, design } = spread;
  if (holders.length === 0) return null;
  const plates = model.plates();
  const nameOf = (well) => (plates > 1 ? `${well.place.name} of plate ${well.place.plate + 1}` : well.place.name);
  const hasBoth = (well) => parents.length === 2 && parents.every((name) => well.beside[name] > 0);
  const low = holders.filter((well) => well.kind !== 'most');
  const tied = low.filter((well) => well.kind === 'tied');
  // For a join: the wells whose reads are what a join formed there gives
  // need no other well to explain them. The others are looked at.
  const formed = join ? holders.filter((well) => says(well.well) === 'join') : [];
  const others = join ? holders.filter((well) => says(well.well) !== 'join') : holders;
  const lowOthers = others.filter((well) => well.kind !== 'most');
  const tiedOthers = lowOthers.filter((well) => well.kind === 'tied');
  const are = (count) => (count === 1 ? 'is' : 'are');

  // ------------------------------------------------------------ in words
  // Without the indices, only wells beside each other can be seen to be tied.
  const known = design.known > 0;
  const tiedTo = known ? 'tied to' : 'beside';
  const unseen = known ? '' : ' Whether they share an index with one cannot be said without the index sheet.';
  const tiedWords = (few, reached) => (few.length === 0 ? ''
    : reached.length === few.length ? `${few.length === 1 ? 'It is' : few.length === 2 ? 'Both are' : `All ${few.length} are`} ${tiedTo} a well with ${MUCH_MORE} times the reads: the reads can have come from there.`
      : `${reached.length === 0 ? 'None' : reached.length} of them ${reached.length <= 1 ? 'is' : 'are'} ${tiedTo} a well with ${MUCH_MORE} times the reads.${unseen}`);
  let lead;
  if (holders.length === 1) lead = `Reported in one well, ${nameOf(holders[0])}.`;
  else if (join && others.length === 0) lead = `Reported in ${wellsCount(holders.length)}, and in every one of them its reads are what a join of ${join.start} and ${join.end} formed in that well gives. No read needs to have come from another well.`;
  else if (join) {
    lead = `In ${formed.length} of its ${wellsCount(holders.length)} the reads are what a join of ${join.start} and ${join.end} formed in that well gives. `
      + `${others.length === 1 ? 'One well holds' : `${others.length} wells hold`} more than that, or ${others.length === 1 ? 'lacks' : 'lack'} one of the two`
      + `${lowOthers.length === 0 ? '.' : `; ${lowOthers.length === others.length ? (others.length === 1 ? 'it has' : 'all have') : `${lowOthers.length} of them have`} less than a tenth of the reads of another well. ${tiedWords(lowOthers, tiedOthers)}`}`;
  } else if (low.length === 0) lead = `Reported in ${wellsCount(holders.length)}, and none of them holds ${MUCH_MORE} times the reads of another: no well looks like the overflow of another.`;
  else lead = `${low.length} of its ${wellsCount(holders.length)} hold less than a tenth of the reads of another well. ${tiedWords(low, tied)}`;

  const top = holders.slice(0, 3).map((well) => `${nameOf(well)} (${readsCount(well.reads)})`);
  const [few, reached] = join ? [lowOthers, tiedOthers] : [low, tied];
  const apart = few.filter((well) => well.kind === 'apart');
  const points = h('ul', { class: 'join-points' },
    h('li', {}, h('b', {}, 'Most reads. '), `${top.join(', ')}${holders.length === 4 ? `; the fourth well holds ${readsCount(holders[3].reads)}` : holders.length > 4 ? `; the other ${wellsCount(holders.length - 3)} hold ${holders[holders.length - 1].reads === holders[3].reads ? readsCount(holders[3].reads) : `${withThousands(holders[holders.length - 1].reads)} to ${readsCount(holders[3].reads)}`}` : ''}.`),
    join
      ? h('li', {}, h('b', {}, 'Formed in the well. '),
        'A join is made anew wherever its two sequences are amplified together, so wells far apart hold the same join without a read having changed wells. ',
        `That accounts for ${formed.length === holders.length ? 'every well here' : `${formed.length} of the ${wellsCount(holders.length)}`}`,
        others.length > 0 ? `; not for ${some(others.map(nameOf))}, where it has more reads than a join of the two gives there, or where one of the two is not reported.` : '.')
      : null,
    h('li', {}, h('b', {}, 'Indices. '), designWords(design)),
    few.length > 0
      ? h('li', {}, h('b', {}, 'Tied wells. '),
        known ? 'A well is tied to another when it shares an index with it or lies beside it. ' : 'Without the indices, only wells that lie beside each other can be seen to be tied. ',
        `Of the ${wellsCount(few.length)} ${join ? 'that a join in the well does not account for and ' : ''}with less than a tenth of the reads of another, ${reached.length === 0 ? 'none' : reached.length} ${reached.length <= 1 ? 'is' : 'are'} ${tiedTo} such a well`,
        reached.length > 0 ? ` (${some(reached.map(nameOf))})` : '',
        reached.length === 0 ? (known ? ': reads that came over would need both indices changed.' : '.')
          : apart.length > 0 ? `; ${apart.length} ${are(apart.length)} not (${some(apart.map(nameOf))})${known ? ', and reads that came over would need both indices changed' : ''}.` : '.')
      : null);

  // ------------------------------------------------------------ the plate
  let selected = holders[0].well;
  const highest = holders[0].reads;
  const share = (reads) => (highest <= 1 ? 1 : Math.max(0.08, Math.log(reads) / Math.log(highest)));
  const byNumber = new Map(wells.map((well) => [well.well, well]));
  const frame = h('div', { class: 'on-plate-frame' });
  const note = h('aside', { class: 'on-plate-note', 'aria-live': 'polite' });

  const select = (number) => {
    selected = number;
    draw();
  };

  function plateOf(plate) {
    const width = LEFT + COLUMNS * PITCH + 18;
    const height = TOP + ROWS * PITCH + 18;
    const here = byNumber.get(selected);
    const marks = [];
    for (const well of wells.filter((entry) => entry.place.plate === plate)) {
      const cx = LEFT + well.place.column * PITCH + PITCH / 2;
      const cy = TOP + well.place.row * PITCH + PITCH / 2;
      const colour = well.reads > 0 ? shade(share(well.reads)) : null;
      const tie = here && here.well !== well.well ? tieOf(here, well) : null;
      const label = [
        `${nameOf(well)}, ${well.donor ?? `well ${well.well}`}`,
        well.reads > 0 ? readsCount(well.reads) : 'not reported here',
        hasBoth(well) ? `has ${parents.join(' and ')}` : null,
        tie && tieWords(tie) ? `${tieWords(tie)} as ${here.place.name}` : null,
      ].filter(Boolean).join(', ');
      const group = h('g', {
        class: `well-button${selected === well.well ? ' selected' : ''}`,
        tabindex: 0,
        role: 'button',
        'aria-label': label,
        'aria-pressed': String(selected === well.well),
        onclick: () => select(well.well),
        onkeydown: (event) => {
          if (event.key === 'Enter' || event.key === ' ') {
            event.preventDefault();
            select(well.well);
          }
        },
      },
      h('circle', { class: 'hit', cx, cy, r: PITCH / 2 }),
      // The wells that share an index with the selected one: a full ring
      // for the forward index, a dashed one for the reverse index.
      tie?.sameForward ? h('circle', { class: 'ring forward', cx, cy, r: RADIUS + 3.2 }) : null,
      tie?.sameReverse ? h('circle', { class: 'ring reverse', cx, cy, r: RADIUS + (tie.sameForward ? 5.6 : 3.2) }) : null,
      h('circle', { class: `well ${well.reads > 0 ? 'filled' : 'unknown'}`, cx, cy, r: RADIUS, fill: colour }),
      well.reads > 0 ? h('text', { class: `well-reads${isDark(colour) ? ' on-dark' : ''}`, x: cx, y: cy + 4, 'text-anchor': 'middle' }, short(well.reads)) : null,
      hasBoth(well) ? h('circle', { class: 'mark-both', cx: cx + RADIUS * 0.72, cy: cy - RADIUS * 0.72, r: 4.5 }) : null);
      tip.on(group, () => [
        h('strong', {}, `${nameOf(well)}  ${well.donor ?? ''}`),
        h('span', {}, well.reads > 0 ? `${readsCount(well.reads)} of this sequence` : 'This sequence is not reported here'),
        parents.map((name) => h('span', {}, `${name}: ${well.beside[name] > 0 ? readsCount(well.beside[name]) : 'not reported'}`)),
        well.forward || well.reverse ? h('span', { class: 'mono' }, `${well.forward ?? '?'} … ${well.reverse ?? '?'}`) : null,
      ]);
      marks.push(group);
    }
    return h('svg', { class: 'plate on-plate', viewBox: `0 0 ${width} ${height}`, role: 'group', 'aria-label': `Plate${plates > 1 ? ` ${plate + 1}` : ''}: the reads of ${allele.name} in every well` },
      h('path', { class: 'plate-body', d: `M22 6H${width - 14}a8 8 0 0 1 8 8V${height - 14}a8 8 0 0 1 -8 8H14a8 8 0 0 1 -8 -8V22Z` }),
      h('rect', { class: 'plate-deck', x: LEFT - 6, y: TOP - 6, width: COLUMNS * PITCH + 12, height: ROWS * PITCH + 12, rx: 10 }),
      Array.from({ length: COLUMNS }, (_, column) => h('text', { class: 'plate-label', x: LEFT + column * PITCH + PITCH / 2, y: TOP - 14, 'text-anchor': 'middle' }, String(column + 1))),
      Array.from({ length: ROWS }, (_, row) => h('text', { class: 'plate-label', x: LEFT - 20, y: TOP + row * PITCH + PITCH / 2 + 5, 'text-anchor': 'middle' }, 'ABCDEFGH'[row])),
      marks);
  }

  /** The wells that have an index of the selected well, those with the sequence named. */
  function sharing(here, which) {
    const index = here[which];
    if (!index) return h('dd', {}, 'not known');
    const others = wells.filter((well) => well.well !== here.well && well[which] === index);
    const holding = others.filter((well) => well.reads > 0).sort((a, b) => b.reads - a.reads);
    return h('dd', {},
      h('code', {}, index),
      h('span', {}, others.length === 0
        ? 'no other well has it'
        : `also in ${wellsCount(others.length)}; ${holding.length === 0 ? 'none of them has this sequence' : `${holding.length} of them ${holding.length === 1 ? 'has' : 'have'} this sequence: ${some(holding.map((well) => `${nameOf(well)} (${withThousands(well.reads)})`), 8)}`}`));
  }

  function noteOf(here) {
    const around = wells.filter((well) => well.well !== here.well && tieOf(here, well).beside && well.reads > 0).sort((a, b) => b.reads - a.reads);
    return [
      h('h5', {}, `${nameOf(here)}${here.donor ? `, ${here.donor}` : ''}`),
      h('dl', { class: 'on-plate-facts' },
        h('div', {}, h('dt', {}, 'This sequence'), h('dd', {}, here.reads > 0 ? readsCount(here.reads) : 'not reported here')),
        parents.map((name) => h('div', {}, h('dt', {}, name), h('dd', {}, here.beside[name] > 0 ? readsCount(here.beside[name]) : 'not reported here'))),
        h('div', {}, h('dt', {}, 'Forward index'), sharing(here, 'forward')),
        h('div', {}, h('dt', {}, 'Reverse index'), sharing(here, 'reverse')),
        h('div', {}, h('dt', {}, 'Beside it'), h('dd', {}, around.length === 0 ? 'no well with this sequence' : some(around.map((well) => `${nameOf(well)} (${withThousands(well.reads)})`), 8)))),
    ];
  }

  function draw() {
    const here = byNumber.get(selected);
    const shown = [...new Set([...holders.map((well) => well.place.plate), here.place.plate])].sort((a, b) => a - b);
    fill(frame, shown.map((plate) => h('div', { class: 'on-plate-one' }, plates > 1 ? h('p', { class: 'help' }, `Plate ${plate + 1}`) : null, plateOf(plate))));
    fill(note, noteOf(here));
    for (const row of table.querySelectorAll('tbody tr')) row.classList.toggle('selected', Number(row.dataset.well) === selected);
  }

  // ------------------------------------------------------------ well by well
  const fromWhere = (well) => {
    if (well.kind === 'most') return h('td', { class: 'absent' }, `no well has ${MUCH_MORE} times its reads`);
    if (well.kind === 'tied') {
      const SHOWN = 3;
      return h('td', {}, well.ties.slice(0, SHOWN).map((tie, at) => [at > 0 ? '; ' : '', h('b', {}, nameOf(tie.well)), ` (${withThousands(tie.well.reads)}): ${tieWords(tie)}`]),
        well.ties.length > SHOWN ? `; and ${well.ties.length - SHOWN} more` : null);
    }
    const count = well.stronger.length;
    const cell = h('td', { class: 'absent' }, `not ${tiedTo} ${count === 1 ? 'the well' : count === 2 ? 'either of the 2 wells' : `any of the ${count} wells`} with ${MUCH_MORE} times its reads`);
    return well.nearest ? explained(cell, `Nearest by its indices is ${nameOf(well.nearest.well)}: ${apartWords(well.nearest)}. A read of that well would need both of its indices changed to be counted here.`) : cell;
  };
  // What the reads of a well say of a join of the two.
  const SAID = {
    join: ['a join formed here', 'Both sequences are in the well, and it has the reads a join of the two is expected to give there.'],
    allele: ['as much as an allele', 'Both sequences are in the well, but it holds the reads of a copy of the gene: far more than a join of the two gives.'],
    open: ['more than a join gives', 'It could be a join of the two here, but it has more reads than a join of them is expected to give in this well, and fewer than an allele holds.'],
    none: ['not a join of the two here', 'One of the two sequences is not in the well, or has no more reads than this sequence: it did not form from them here.'],
  };
  const inTheWell = (well) => {
    const [label, meaning] = SAID[says(well.well) ?? 'none'];
    return explained(h('td', { class: says(well.well) === 'join' ? 'absent' : 'here' }, label), meaning);
  };
  // What a join in the well does not account for comes first.
  const listed = join ? [...others, ...formed] : holders;
  const index = (text) => h('td', { class: 'index' }, text ?? '');
  const table = h('table', { class: 'difference-table join-table on-plate-table' },
    h('thead', {}, h('tr', {},
      th('Well', 'Where the donor stands on the plate. The wells follow the rows of the index sheet along the rows of the plate: row 1 is A1, row 12 is A12, row 13 is B1. Select a well to mark it on the plate.'),
      th('Donor', 'The donor of the well, as the index sheet names it.'),
      th('Reads', 'Reads of this sequence in the well.', { class: 'n' }),
      join ? th(join.start, 'Reads of the sequence it starts like, in the same well. Empty where it is not reported.', { class: 'n' }) : null,
      join ? th(join.end, 'Reads of the sequence it ends like, in the same well. Empty where it is not reported.', { class: 'n' }) : null,
      join ? th('In the well', 'What the reads of the well say of a join of the two: whether they are what a join formed in this well gives. Wells for which they are not come first.') : null,
      join ? th('A join would give', 'The reads a join of the two is expected to give in this well, from their reads there and the rate of joining on this plate. Empty where it cannot be a join of the two. Marked where the reads of the well are not those of a join: too many for one, or as many as an allele holds.', { class: 'n' }) : null,
      th('Forward index', 'The index at the start of the reads of this well, as the index sheet has it.'),
      th('Reverse index', 'The index at the end of the reads of this well, as the index sheet has it.'),
      th(`${known ? 'Tied to' : 'Beside'} a well with ${MUCH_MORE} times its reads`, `Wells that hold at least ${MUCH_MORE} times the reads of this sequence and share an index with this well or lie beside it. Reads of such a well can end up in this one: by a read that carries one index of each well, or by liquid that passed between neighbours. Where no such well is tied to it, the reads did not come over that way.`))),
    h('tbody', {}, listed.map((well) => {
      const would = expected(well.well);
      return h('tr', { 'data-well': well.well },
        h('td', {}, h('button', { type: 'button', class: 'link', onclick: () => select(well.well) }, nameOf(well))),
        h('td', {}, well.donor ?? ''),
        h('td', { class: 'n here' }, withThousands(well.reads)),
        parents.map((name) => h('td', { class: `n${well.beside[name] > 0 ? '' : ' absent'}` }, well.beside[name] > 0 ? withThousands(well.beside[name]) : 'none')),
        join ? inTheWell(well) : null,
        join ? h('td', { class: `n${would !== null && says(well.well) !== 'join' ? ' near' : ''}` }, would === null ? '' : would >= 10 ? withThousands(Math.round(would)) : would.toFixed(1)) : null,
        index(well.forward),
        index(well.reverse),
        fromWhere(well));
    })));

  draw();
  const summary = holders.length === 1
    ? `in one well, ${nameOf(holders[0])}`
    : `in ${wellsCount(holders.length)}${few.length > 0 ? `; ${reached.length} of ${few.length} with few reads ${are(few.length === 1 ? reached.length : 2)} ${tiedTo} a well with many` : ''}`;
  return h('details', { class: 'comparison folded on-plate-section' },
    h('summary', {}, h('strong', {}, 'On the plate'), h('span', {}, summary)),
    h('p', { class: 'join-lead' }, h('strong', {}, lead)),
    points,
    h('div', { class: 'on-plate-figure' }, frame, note),
    h('ul', { class: 'chart-legend join-legend on-plate-legend' },
      h('li', {}, 'The number in a well: its reads of this sequence.'),
      join ? h('li', {}, h('svg', { viewBox: '0 0 14 14', 'aria-hidden': 'true' }, h('circle', { class: 'mark-both', cx: 7, cy: 7, r: 4.5 })), `has ${join.start} and ${join.end}`) : null,
      design.known > 0 ? explained(h('li', {}, h('svg', { viewBox: '0 0 14 14', 'aria-hidden': 'true' }, h('circle', { class: 'ring forward', cx: 7, cy: 7, r: 5.5 })), 'same forward index as the selected well'), 'A read of the selected well that carries the reverse index of another well is given to one of these wells, if the sheet has a row with that pair of indices.') : null,
      design.known > 0 ? explained(h('li', {}, h('svg', { viewBox: '0 0 14 14', 'aria-hidden': 'true' }, h('circle', { class: 'ring reverse', cx: 7, cy: 7, r: 5.5 })), 'same reverse index'), 'A read of the selected well that carries the forward index of another well is given to one of these wells, if the sheet has a row with that pair of indices.') : null,
      h('li', {}, 'Select a well to see its indices and the wells that share them.')),
    h('h5', {}, 'Well by well'),
    h('div', { class: 'table-scroll on-plate-scroll' }, table));
}
