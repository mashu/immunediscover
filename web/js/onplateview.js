// Where a sequence lies on the plate: its reads in every well, the two
// indices of the wells, and from which other well its reads could come.

import { h, fill, tip } from './dom.js';
import { explained, th } from './explain.js';
import { spreadOf, tieOf } from './onplate.js';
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
  const of = (count, which) => `${which} indices differ in ${count} base${count === 1 ? '' : 's'}`;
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
 * the reads of a named sequence in a well (by its number); `beside`
 * names other sequences whose reads are shown with it, for a chimera the
 * two it could be joined from.
 */
export function onPlate(allele, { model, readsIn, saidOf = () => undefined, beside: parents = [] }) {
  if (!model || model.wells.size === 0) return null;
  const spread = spreadOf(model, (well) => readsIn(allele.name, well), Object.fromEntries(parents.map((name) => [name, (well) => readsIn(name, well)])), (well) => saidOf(allele.name, well));
  const { holders, wells, design, said } = spread;
  if (holders.length === 0) return null;
  const plates = model.plates();
  const nameOf = (well) => (plates > 1 ? `${well.place.name} of plate ${well.place.plate + 1}` : well.place.name);
  const hasBoth = (well) => parents.length === 2 && parents.every((name) => well.beside[name] > 0);
  // Wells with few reads: another well has at least ten times as many.
  const few = holders.filter((well) => well.kind !== null && well.kind !== 'most');
  const reached = few.filter((well) => well.kind === 'tied');
  const apart = few.filter((well) => well.kind === 'apart');
  const many = holders.filter((well) => well.kind === 'most');
  const known = design.known > 0;

  // ------------------------------------------------------------ in words
  // The wells come with most reads first.
  const sources = some((said ? many : holders).slice(0, 4).map((well) => `${nameOf(well)} (${readsCount(well.reads)})`), 4);
  let lead;
  if (!said) lead = `This sequence is reported in ${wellsCount(holders.length)}. Whether the reads of a well could have come from another well is not in the table: give the step “Chimeras” the index sheet of the plate and run it again.`;
  else if (holders.length === 1) lead = `This sequence is reported in one well, ${nameOf(holders[0])}, with ${readsCount(holders[0].reads)}.`;
  else if (few.length === 0) lead = `This sequence is reported in ${wellsCount(holders.length)}, with similar numbers of reads in each. No well has so few reads beside another that its reads could be spill-over from that well.`;
  else if (reached.length === few.length) lead = `This sequence has many reads in ${wellsCount(many.length)} and few reads in ${wellsCount(few.length)}. Every well with few reads ${known ? 'shares an index with a well that has many, or lies next to one' : 'lies next to a well that has many'}: its reads can have come from there.`;
  else if (reached.length === 0) lead = `This sequence has many reads in ${wellsCount(many.length)} and few reads in ${wellsCount(few.length)}. None of the wells with few reads ${known ? 'shares an index with a well that has many or lies next to one' : 'lies next to a well that has many'}, so the sequence was not carried over from there: it arose in those wells themselves.`;
  else lead = `This sequence has many reads in ${wellsCount(many.length)} and few reads in ${wellsCount(few.length)}. ${reached.length} of the wells with few reads ${known ? `share an index with a well that has many, or lie next to one` : 'lie next to a well that has many'}: their reads can have come from there. The other ${apart.length} ${apart.length === 1 ? 'does' : 'do'} not, so in ${apart.length === 1 ? 'it' : 'them'} the sequence arose in the well itself.`;

  const points = h('ul', { class: 'join-points' },
    holders.length > 1 ? h('li', {}, h('b', {}, 'Where the reads are. '),
      `The most reads are in ${sources}. `,
      few.length > 0 ? `“Few reads” means that another well has at least 10 times as many reads of this sequence: ${some(few.map((well) => `${nameOf(well)} (${withThousands(well.reads)})`), 8)}.` : null) : null,
    h('li', {}, h('b', {}, 'How reads get into another well. '),
      'The reads of all wells are sequenced together and told apart by the two indices at their ends. ',
      designWords(design),
      ' Liquid can also pass between wells that lie next to each other on the plate.'),
    parents.length === 2 ? h('li', {}, h('b', {}, 'The two sequences it could be joined from. '),
      `A dot marks the wells in which both ${parents[0]} and ${parents[1]} are reported. A chimera is made in the well from the two, so wells far apart can have the same chimera without any read having moved.`) : null);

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
  // Where the few reads of a well can have come from, in plain words.
  const fromWhere = (well) => {
    if (well.kind === null) return h('td', { class: 'absent' }, 'not in the table');
    if (well.kind === 'most') return h('td', { class: 'absent' }, 'one of the wells with the most reads');
    if (well.kind === 'tied') {
      const SHOWN = 3;
      return h('td', {}, 'possibly from ', well.ties.slice(0, SHOWN).map((tie, at) => [at > 0 ? ', or ' : '', h('b', {}, nameOf(tie.well)), ` (${tieWords(tie)})`]),
        well.ties.length > SHOWN ? `, or ${well.ties.length - SHOWN} more wells` : null);
    }
    const cell = h('td', { class: 'absent' }, known ? 'shares no index with a well that has many reads, and is not next to one' : 'not next to a well that has many reads');
    return well.nearest ? explained(cell, `The well with many reads whose indices are most like those of this well is ${nameOf(well.nearest.well)}: ${apartWords(well.nearest)}. A read of that well would need both of its indices changed to be counted here.`) : cell;
  };
  const index = (text) => h('td', { class: 'index' }, text ?? '');
  const table = h('table', { class: 'difference-table join-table on-plate-table' },
    h('thead', {}, h('tr', {},
      th('Well', 'Where the donor stands on the plate. The wells follow the rows of the index sheet along the rows of the plate: row 1 is A1, row 12 is A12, row 13 is B1. Select a well to mark it on the plate.'),
      th('Donor', 'The donor of the well, as the index sheet names it.'),
      th('Reads', 'Reads of this sequence in the well.', { class: 'n' }),
      parents.map((name) => th(name, `Reads of ${name} in the same well. “none” where it is not reported there.`, { class: 'n' })),
      th('Forward index', 'The index at the start of the reads of this well, as the index sheet has it.'),
      th('Reverse index', 'The index at the end of the reads of this well, as the index sheet has it.'),
      th('Could its reads come from another well?', `For a well with few reads: the wells that have at least 10 times as many reads of this sequence and share an index with it or lie next to it. Reads of such a well can end up in this one, through a read that carries one index of each well or through liquid that passed between neighbours.`))),
    h('tbody', {}, holders.map((well) => {
      return h('tr', { 'data-well': well.well },
        h('td', {}, h('button', { type: 'button', class: 'link', onclick: () => select(well.well) }, nameOf(well))),
        h('td', {}, well.donor ?? ''),
        h('td', { class: 'n here' }, withThousands(well.reads)),
        parents.map((name) => h('td', { class: `n${well.beside[name] > 0 ? '' : ' absent'}` }, well.beside[name] > 0 ? withThousands(well.beside[name]) : 'none')),
        index(well.forward),
        index(well.reverse),
        fromWhere(well));
    })));

  draw();
  const summary = holders.length === 1
    ? `in one well, ${nameOf(holders[0])}`
    : `in ${wellsCount(holders.length)}${few.length > 0 ? `; ${few.length} of them with few reads` : ''}`;
  return h('details', { class: 'comparison folded on-plate-section' },
    h('summary', {}, h('strong', {}, 'On the plate'), h('span', {}, summary)),
    h('p', { class: 'join-lead' }, h('strong', {}, lead)),
    points,
    h('div', { class: 'on-plate-figure' }, frame, note),
    h('ul', { class: 'chart-legend join-legend on-plate-legend' },
      h('li', {}, 'The number in a well: its reads of this sequence.'),
      parents.length === 2 ? h('li', {}, h('svg', { viewBox: '0 0 14 14', 'aria-hidden': 'true' }, h('circle', { class: 'mark-both', cx: 7, cy: 7, r: 4.5 })), `has ${parents[0]} and ${parents[1]}`) : null,
      design.known > 0 ? explained(h('li', {}, h('svg', { viewBox: '0 0 14 14', 'aria-hidden': 'true' }, h('circle', { class: 'ring forward', cx: 7, cy: 7, r: 5.5 })), 'same forward index as the selected well'), 'A read of the selected well that carries the reverse index of another well is given to one of these wells, if the sheet has a row with that pair of indices.') : null,
      design.known > 0 ? explained(h('li', {}, h('svg', { viewBox: '0 0 14 14', 'aria-hidden': 'true' }, h('circle', { class: 'ring reverse', cx: 7, cy: 7, r: 5.5 })), 'same reverse index'), 'A read of the selected well that carries the forward index of another well is given to one of these wells, if the sheet has a row with that pair of indices.') : null,
      h('li', {}, 'Select a well to see its indices and the wells that share them.')),
    h('h5', {}, 'Well by well'),
    h('div', { class: 'table-scroll on-plate-scroll' }, table));
}
