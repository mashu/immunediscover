// Possible spill-over on the plate: the marks on the wells whose donor
// may hold reads of another well, the arrows from the wells those reads
// may come from, and what the note of such a well says. Which wells
// these are is worked out by the program (`search exact`); here it is
// drawn.

import { h } from './dom.js';
import { explained, th } from './explain.js';
import { COLUMNS, ROWS } from './platemodel.js';
import { withThousands } from './tables.js';

const plural = (count, word) => `${withThousands(count)} ${word}${count === 1 ? '' : 's'}`;

export const MEANING = {
  few: 'Alleles with at least three reads and less than half the reads of the main allele of their gene in this donor. Those with too few reads to be reported as alleles of the donor are counted too. Alleles that have few reads in most donors are left out: they are read poorly wherever they are.',
  mark: 'The donor has far more alleles with few reads than the other donors of the plate, and half of them or more (at least five) are alleles that one other well carries, in a share of its reads at least three times as large. Reads of that well may have ended up in this one. The arrow comes from that well.',
};

/**
 * The wells of a plate whose donor may hold reads of another well, each
 * with the wells those reads may come from:
 * `[{ well, few, from: [{ donor, alleles, well }] }]`. `well` of a source
 * is `null` when its donor has no well on this plate.
 */
export function spillOn(model, plate) {
  return [...model.wells.values()]
    .filter((well) => well.place.plate === plate && well.spill?.possible)
    .map((well) => ({
      well,
      few: well.spill.few,
      from: well.spill.from.map(({ donor, alleles }) => {
        const source = model.wells.get(model.wellOfDonor.get(donor));
        return { donor, alleles, well: source && source.place.plate === plate ? source : null };
      }),
    }));
}

/** The path of an arrow between two points of the plate, and of its head. */
export function arrowBetween([x1, y1], [x2, y2], radius, pitch) {
  const length = Math.hypot(x2 - x1, y2 - y1) || 1;
  const [ux, uy] = [(x2 - x1) / length, (y2 - y1) / length];
  const head = 9;
  const [sx, sy] = [x1 + ux * radius * 0.45, y1 + uy * radius * 0.45];
  const [ex, ey] = [x2 - ux * (radius - 1), y2 - uy * (radius - 1)];
  // Straight between neighbours; bowed over the wells that lie between.
  const bow = length > pitch * 1.6 ? Math.min(34, length * 0.16) : 0;
  const [mx, my] = [(sx + ex) / 2 + uy * bow, (sy + ey) / 2 - ux * bow];
  const [ax, ay] = bow ? [ex - mx, ey - my] : [ux, uy];
  const arrives = Math.hypot(ax, ay) || 1;
  const [dx, dy] = [ax / arrives, ay / arrives];
  const [bx, by] = [ex - dx * head, ey - dy * head];
  const round = (number) => Math.round(number * 10) / 10;
  return {
    line: bow ? `M${round(sx)} ${round(sy)}Q${round(mx)} ${round(my)} ${round(bx)} ${round(by)}` : `M${round(sx)} ${round(sy)}L${round(bx)} ${round(by)}`,
    head: `M${round(ex)} ${round(ey)}L${round(bx - dy * head * 0.55)} ${round(by + dx * head * 0.55)}L${round(bx + dy * head * 0.55)} ${round(by - dx * head * 0.55)}Z`,
  };
}

/**
 * What is drawn over the wells: a ring and the number of alleles with
 * few reads on every marked well, and the arrows. `centre(well)` gives
 * the middle of a well; `selected` is the number of the well whose note
 * is open, beside which the marks of the other wells fade.
 */
export function spillMarks(spills, { centre, radius, pitch, arrows, selected }) {
  return spills.map(({ well, few, from }) => {
    const [cx, cy] = centre(well);
    const faded = selected !== null && selected !== undefined && selected !== well.well;
    return h('g', { class: `spill${faded ? ' faded' : ''}`, 'aria-hidden': 'true' },
      h('circle', { class: 'spill-ring', cx, cy, r: radius + 3.5 }),
      arrows
        ? from.filter((source) => source.well).map((source) => {
            const path = arrowBetween(centre(source.well), [cx, cy], radius, pitch);
            const width = 2 + Math.min(source.alleles, 8) * 0.35;
            return h('g', { class: 'spill-arrow' },
              h('path', { class: 'casing', d: path.line, 'stroke-width': width + 3 }),
              h('path', { class: 'line', d: path.line, 'stroke-width': width }),
              h('path', { class: 'head', d: path.head }));
          })
        : null,
      h('g', { class: 'spill-count' },
        h('circle', { cx: cx - radius * 0.78, cy: cy - radius * 0.78, r: 7.5 }),
        h('text', { x: cx - radius * 0.78, y: cy - radius * 0.78 + 3.4 }, String(few))));
  });
}

const warnIcon = () => h('svg', { viewBox: '0 0 18 18', 'aria-hidden': 'true' },
  h('path', { class: 'spill-warn', d: 'M9 1.5L17 16H1Z' }),
  h('path', { class: 'spill-warn-mark', d: 'M9 6.5V11M9 13V13.6' }));

export const arrowIcon = () => h('svg', { class: 'spill-arrow-icon', viewBox: '0 0 22 10', 'aria-hidden': 'true' },
  h('path', { class: 'line', d: 'M1 5H14' }),
  h('path', { class: 'head', d: 'M21 5L13 1V9Z' }));

/** The line above the plate: how many donors are marked, what the marks mean, and a tick for the arrows. */
export function spillLine(spills, arrows, change) {
  if (spills.length === 0) return null;
  return h('div', { class: 'spill-line', role: 'status' }, warnIcon(),
    h('p', {},
      h('strong', {}, `${spills.length === 1 ? 'One donor' : `${spills.length} donors`} may hold reads of another well. `),
      explained(h('span', {}, `${spills.length === 1 ? 'It has' : 'Each has'} far more alleles with few reads than the other donors, and most of them are alleles of the well the arrow comes from.`), MEANING.mark),
      h('label', {}, h('input', { type: 'checkbox', checked: arrows, onchange: (event) => change({ arrows: event.target.checked }) }), 'Arrows')));
}

/** The key under the plate. */
export function spillKey() {
  return explained(h('span', { class: 'legend-key' }, arrowIcon(), 'possible spill-over, from the well the arrow comes from'), MEANING.mark);
}

const wellName = (well) => `${'ABCDEFGH'[well.place.row % ROWS]}${(well.place.column % COLUMNS) + 1}`;

/**
 * In the note of a well: how many alleles with few reads the donor has,
 * and, when it is marked, which wells may have given them, with the
 * reported alleles among them.
 */
export function spillNote(well, model) {
  const spill = well.spill;
  if (!spill?.possible) return null;
  const sources = spill.from.map(({ donor, alleles }) => {
    const source = model.wells.get(model.wellOfDonor.get(donor));
    return { donor, alleles, name: source ? `${wellName(source)} (${donor})` : donor };
  });
  const nameOf = new Map(sources.map((source) => [source.donor, source.name]));
  const reported = (well.known ?? []).filter((allele) => allele.fewReads).sort((a, b) => (a.allele < b.allele ? -1 : 1));
  const accounted = sources.map((source) => `${source.alleles} of them are alleles of well ${source.name}`).join(', and ');
  return h('div', { class: 'spill-note' },
    h('h4', {}, `Possible spill-over from ${sources.map((source) => source.name).join(' and ')}`),
    h('p', {}, 'This donor has ', explained(h('span', {}, `${plural(spill.few, 'allele')} with few reads`), MEANING.few),
      `, far more than the other donors of the plate. ${accounted[0].toUpperCase()}${accounted.slice(1)}, where they have a far larger share of the reads. Reads of ${sources.length === 1 ? 'that well' : 'those wells'} may have ended up in this one.`),
    reported.length === 0
      ? h('p', {}, 'None of them has enough reads to be reported as an allele of this donor, so the alleles listed below are not changed by it.')
      : [
          h('p', {}, reported.length === 1
            ? 'One of them has enough reads to be reported as an allele of this donor. If a well stands beside it, it may not be the donor’s own.'
            : `${reported.length} of them have enough reads to be reported as alleles of this donor. Those with a well beside them may not be the donor’s own.`),
          h('table', {},
            h('thead', {}, h('tr', {},
              h('th', {}, 'Allele'),
              th('Reads here', 'Reads of this donor that show the allele.', { class: 'n' }),
              th('Share', 'The reads of the allele beside those of the allele of the same gene with the most reads in this donor.', { class: 'n' }),
              th('May come from', 'The well that carries the allele as one of its own, with its reads there. Empty: no well accounts for it.'))),
            h('tbody', {}, reported.map((allele) => h('tr', {},
              h('td', {}, h('span', { class: 'allele' }, allele.allele)),
              h('td', { class: 'n' }, allele.reads === null ? '' : withThousands(allele.reads)),
              h('td', { class: 'n' }, allele.ratio === null ? '' : allele.ratio.toFixed(2)),
              h('td', {}, allele.spillFrom
                ? h('span', { class: 'from' }, arrowIcon(), nameOf.get(allele.spillFrom) ?? allele.spillFrom, allele.spillFromReads === null ? null : h('span', { class: 'other' }, `${withThousands(allele.spillFromReads)} reads`))
                : h('span', { class: 'other' }, 'no well')))))),
        ]);
}
