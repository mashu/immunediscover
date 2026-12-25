// Possible spill-over on the plate: the marks on the wells whose donor
// may hold reads of another well, the arrows from the wells those reads
// may come from, and what the note of such a well says. Which wells
// these are is worked out by the program (`search exact`); here it is
// drawn.

import { h } from './dom.js';
import { explained, th } from './explain.js';
import { RULE, inWords } from './spill.js';
import { withThousands } from './tables.js';

const GUIDE = 'https://mashu.github.io/immunediscover/commands/#possible-spill-over';

const plural = (count, word) => `${withThousands(count)} ${word}${count === 1 ? '' : 's'}`;

export const MEANING = {
  few: `Alleles with at least ${inWords(RULE.reads)} reads and less than ${inWords(RULE.few)} the reads of the main allele of their gene in this donor. Those with too few reads to be reported as alleles of the donor are counted too. Alleles that have few reads in most donors are left out: they are read poorly wherever they are.`,
  mark: `The donor has far more alleles with few reads than the other donors of the plate, and ${inWords(RULE.accounts)} of them or more (at least ${inWords(RULE.alleles)}) are alleles that one other well carries, in a share of its reads at least ${inWords(RULE.times)} times as large. Reads of that well may have ended up in this one. The arrow comes from that well.`,
};

/**
 * The wells of a plate whose donor may hold reads of another well, each
 * with the wells those reads may come from:
 * `[{ well, few, from: [{ donor, alleles, well }] }]`. `donor` of a
 * source is its name as the program wrote it (`D07`, or `D07 (well 31)`
 * for a donor that sits in several wells); `well` is `null` when that
 * well is not on this plate, or cannot be told.
 */
export function spillOn(model, plate) {
  return [...model.wells.values()]
    .filter((well) => well.place.plate === plate && well.spill?.possible)
    .map((well) => ({
      well,
      few: well.spill.few,
      from: well.spill.from.map(({ donor, alleles }) => {
        const source = model.wellAt(model.wellNamed(donor));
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

/**
 * The line above the plate: how many donors are marked and what the
 * marks mean. The wells are marked in the view "Possible spill-over";
 * from another view the line leads there. `shown` says that this view
 * is on.
 */
export function spillLine(spills, shown, change) {
  if (spills.length === 0) return null;
  const has = spills.length === 1 ? 'It has' : 'Each has';
  return h('div', { class: 'spill-line', role: 'status' }, warnIcon(),
    h('p', {},
      h('strong', {}, `${spills.length === 1 ? 'One donor' : `${spills.length} donors`} may hold reads of another well. `),
      shown
        ? [explained(h('span', {}, `${has} far more alleles with few reads than the other donors, and most of them are alleles of the well the arrow comes from.`), MEANING.mark),
          ' Select a marked well to see the rule and what it found there.']
        : [explained(h('span', {}, `${has} far more alleles with few reads than the other donors, and most of them are alleles of one other well.`), MEANING.mark), ' ',
          h('button', { type: 'button', class: 'link', onclick: () => change({ metric: 'spill', selected: null }) }, 'Show the wells')]));
}

/** The key under the plate. */
export function spillKey() {
  return explained(h('span', { class: 'legend-key' }, arrowIcon(), 'possible spill-over, from the well the arrow comes from'), MEANING.mark);
}

/**
 * Another well as the note names it: its place and its donor. `other` is
 * `{ donor, well }` (`PlateModel.wellAt`); a well that cannot be placed
 * is named by its donor alone.
 */
const namedWell = (model, other) => {
  const well = model.wellAt(other);
  return well ? `${well.place.name} (${well.donor})` : other.donor;
};

/** What tells one other well from the next: its number, or its donor where the table names no well. */
export const keyOf = (other) => (other.well === null || other.well === undefined ? `donor ${other.donor}` : `well ${other.well}`);

const percent = (share) => (share === null ? '' : `${(100 * share).toFixed(share < 0.001 ? 3 : 2)}%`);
const timesText = (times) => (times === null ? '' : `×${times >= 10 ? Math.round(times) : times.toFixed(1)}`);

/**
 * The other wells, by how well each explains the alleles with few reads
 * of a well: `[{ donor, well, accounts, foreign, found, named }]`, the
 * most likely origin first. `rests` is what the program wrote of the
 * well (`well.spill.rests`). Two wells of one donor are two wells.
 *
 * `accounts`: how many of the alleles the well accounts for (its donor
 * carries them as main alleles, in at least `RULE.times` times the share of
 * the reads). `foreign`: how many alleles the reads of that well would
 * bring, the main alleles of its donor that are not main alleles here;
 * `found`: how many of those are here with few reads. A well that gave
 * some of its reads gave some of every allele, so of two wells that
 * account for as many, the one with fewer of its alleles missing comes
 * first. `named` says that the program named the well for the donor.
 */
export function wellsBehind(rests) {
  const wells = new Map();
  for (const allele of rests) {
    for (const other of allele.others) {
      const well = wells.get(keyOf(other)) ?? { donor: other.donor, well: other.well ?? null, accounts: 0, foreign: other.foreign ?? null, found: other.found ?? null, named: false };
      if (other.accounts) well.accounts += 1;
      if (other.named) well.named = true;
      wells.set(keyOf(other), well);
    }
  }
  const missing = (well) => (well.foreign === null ? 0 : well.foreign - well.found);
  return [...wells.values()]
    .filter((well) => well.accounts > 0)
    .sort((a, b) => b.accounts - a.accounts || missing(a) - missing(b) || Number(b.named) - Number(a.named) || a.donor.localeCompare(b.donor, 'en', { numeric: true }) || (a.well ?? 0) - (b.well ?? 0));
}

/**
 * The alleles with few reads of a donor beside one other well:
 * `[{ allele, reads, share, reported, wells, there }]`, where `wells` is
 * the number of wells that carry the allele as a main allele and `there`
 * is `{ reads, share, times, accounts }` in the other well (`key` is its
 * `keyOf`), or null when the allele is not a main allele there. Those
 * the well accounts for come first, the largest difference of share
 * first.
 */
export function besideWell(rests, key) {
  return rests
    .map((allele) => ({
      allele: allele.allele, reads: allele.reads, share: allele.share, reported: allele.reported,
      wells: allele.others.length, there: allele.others.find((other) => keyOf(other) === key) ?? null,
    }))
    .sort((a, b) => Number(b.there?.accounts ?? false) - Number(a.there?.accounts ?? false)
      || Number(b.there !== null) - Number(a.there !== null)
      || (b.there?.times ?? 0) - (a.there?.times ?? 0)
      || a.allele.localeCompare(b.allele, 'en', { numeric: true }));
}

const SHOWN = 5;

/**
 * What a mark rests on: the wells that account for the alleles with few
 * reads of the donor, and the alleles one by one, here and in the well
 * chosen among them. `view` is `{ against, change }`: the well chosen
 * (its `keyOf`), and what to call to choose another.
 */
function restsOn(rests, model, view) {
  const wells = wellsBehind(rests);
  const chosen = wells.find((well) => keyOf(well) === view.against) ?? wells[0] ?? null;
  if (!chosen) return h('p', {}, 'No other well carries any of them as a main allele in a far larger share of its reads.');
  const shown = wells.filter((well, at) => at < SHOWN || well.named || well === chosen);
  const rest = wells.length - shown.length;
  const rows = besideWell(rests, keyOf(chosen));
  const held = rows.filter((row) => row.there?.accounts);
  const times = held.map((row) => row.there.times);
  const name = namedWell(model, chosen);
  // Wells that explain the alleles about as well as the one that is named:
  // one allele fewer accounted for at most, one more of their own missing at most.
  const top = wells.find((well) => well.named) ?? wells[0];
  const missing = (well) => (well.foreign === null ? 0 : well.foreign - well.found);
  const close = wells.filter((well) => !well.named && well !== top && well.accounts >= top.accounts - 1 && missing(well) <= missing(top) + 1);
  const closeText = close.length === 0 ? null
    : close.length <= 3 ? `${close.map((well) => namedWell(model, well)).join(' and ')} ${close.length === 1 ? 'explains' : 'explain'} them about as well as ${namedWell(model, top)}: the reads may come from there as well.`
    : `${close.length} other wells explain them about as well as ${namedWell(model, top)}: no single well stands out, and the reads may come from several.`;
  return [
    h('h5', {}, 'Which well explains them'),
    h('table', { class: 'spill-wells' },
      h('thead', {}, h('tr', {},
        h('th', {}, 'Well'),
        th(`Of the ${rests.length} alleles here`, `How many of this donor’s alleles with few reads the other well accounts for: its donor carries them as main alleles, in at least ${inWords(RULE.times)} times the share of its reads. The well that accounts for the most is named as the one the reads may come from.`),
        th('Of its own alleles, found here', 'The reads of a well would bring every allele of its donor that this donor does not carry. The count says how many such alleles the other donor has, and how many of them are found here in few reads. Nearly all for the well the reads come from; for a well that only happens to share some common alleles, many are missing. Of two wells that account for as many alleles, the one with fewer missing is named.', { class: 'n' }))),
      h('tbody', {}, shown.map((well) => h('tr', { class: well === chosen ? 'chosen' : null },
        h('td', {}, h('button', { type: 'button', 'aria-pressed': String(well === chosen), title: 'List the alleles beside this well', onclick: () => view.change({ against: keyOf(well) }) },
          well.named ? arrowIcon() : null, namedWell(model, well))),
        h('td', {}, h('div', { class: 'accounts' }, h('span', { class: 'bar-track' }, h('i', { class: 'bar', style: `width:${(100 * well.accounts) / rests.length}%` })), h('span', {}, well.accounts))),
        h('td', { class: 'n' }, well.foreign === null ? '' : `${well.found} of ${well.foreign}`))))),
    rest > 0 ? h('p', { class: 'other' }, `${plural(rest, 'more well')} ${rest === 1 ? 'accounts' : 'account'} for ${shown.at(-1).accounts === 1 ? 'one each' : `${shown.at(-1).accounts} or fewer each`}.`) : null,
    closeText && top.named ? h('p', {}, closeText) : null,
    h('h5', {}, `The alleles, here and in ${name}`),
    h('p', {}, held.length === 0
      ? `None of the ${rests.length} alleles has ${inWords(RULE.times)} times the share of the reads in ${name}.`
      : `${held.length === rests.length ? (rests.length === 1 ? 'The allele is a main allele' : `All ${rests.length} are main alleles`) : `${held.length} of the ${rests.length} are main alleles`} of ${name}, with ${times.length > 1 && Math.min(...times) !== Math.max(...times) ? `${timesText(Math.min(...times)).slice(1)} to ${timesText(Math.max(...times)).slice(1)}` : timesText(times[0]).slice(1)} times the share of the reads there.`),
    h('table', {},
      h('thead', {},
        h('tr', {},
          h('th', { rowspan: 2 }, 'Allele'),
          h('th', { colspan: 2, class: 'group' }, 'In this well'),
          h('th', { colspan: 2, class: 'group' }, `In ${name.split(' ')[0]}`),
          th('Times', `The share of the reads in the other well beside the share here. From ${RULE.times} times the other well accounts for the allele: a well that gave some of its reads has each of its alleles in a far larger share than the well that received them.`, { rowspan: 2, class: 'n' }),
          th('Wells', `How many wells of the plate carry the allele as a main allele: with at least ${inWords(RULE.reads)} reads, and not as one of their alleles with few reads. An allele that one well carries points to that well; one that many carry could come from any of them.`, { rowspan: 2, class: 'n' })),
        h('tr', {},
          th('Reads', 'Reads of this donor that show the allele.', { class: 'n' }),
          th('Share', 'Those reads as a share of all reads of this donor that show an allele.', { class: 'n' }),
          th('Reads', 'Reads of the other donor that show the allele. Empty when it is not a main allele there.', { class: 'n' }),
          th('Share', 'Those reads as a share of all reads of the other donor that show an allele.', { class: 'n' }))),
      h('tbody', {}, rows.map((row) => h('tr', { class: row.there?.accounts ? null : 'not-there' },
        h('td', {}, h('span', { class: `allele${row.reported ? ' reported' : ''}` }, row.allele)),
        h('td', { class: 'n' }, row.reads === null ? '' : withThousands(row.reads)),
        h('td', { class: 'n' }, percent(row.share)),
        h('td', { class: 'n' }, row.there ? withThousands(row.there.reads) : '–'),
        h('td', { class: 'n' }, row.there ? percent(row.there.share) : '–'),
        h('td', { class: 'n' }, row.there ? timesText(row.there.times) : '–'),
        h('td', { class: 'n' }, row.wells))))),
    rests.some((row) => row.reported)
      ? h('p', { class: 'other' }, h('span', { class: 'allele reported' }, 'In bold'), ': reported as an allele of this donor. The others have too few reads to be reported.')
      : h('p', { class: 'other' }, 'None of them has enough reads to be reported as an allele of this donor.'),
  ];
}

const numberText = (number) => (Number.isInteger(number) ? String(number) : number.toFixed(1));

/**
 * The rule by which a well is marked, step by step, each with what it
 * found for this donor. `spill` is `well.spill`; `sources` are the wells
 * named for it, as `[{ name, alleles }]`.
 */
function ruleFor(spill, sources) {
  const limit = spill.limit ?? null;
  const stands = spill.few >= RULE.alleles && (limit === null || spill.few > limit);
  const step = (title, found, how) => h('li', {}, h('strong', {}, title), ' ', found, h('span', { class: 'how' }, how));
  return h('ol', { class: 'spill-rule' },
    step('Alleles with few reads are counted.', `This donor has ${spill.few}.`,
      `An allele has few reads when it has at least ${RULE.reads} reads and less than ${inWords(RULE.few)} the reads of the main allele of its gene in the donor. Alleles with too few reads to be reported as alleles of the donor are counted too: most reads of another well are among those. An allele that has few reads in most of the donors that have it is left out, because it is read poorly everywhere; donors that may have it from one other well do not count for that.`),
    step('The donor must have far more of them than the other donors.',
      limit === null ? '' : stands
        ? `The limit of this plate is ${numberText(limit)}, and this donor is above it.`
        : spill.few < RULE.alleles
          ? `This donor has fewer than ${RULE.alleles}.`
          : `The limit of this plate is ${numberText(limit)}, and this donor is not above it.`,
      `Every donor has a few. A donor stands out with at least ${RULE.alleles}, and with more than the limit of the plate: the median of the donors plus ${inWords(RULE.fence)} times the distance from the lower quartile to the median.`),
    step('One other well must account for most of them.',
      sources.length > 0
        ? `${sources.map((source) => `${source.name} accounts for ${source.alleles}`).join(', and ')} of the ${spill.few}.`
        : stands ? 'No well does for this donor.' : 'Not asked of this donor, which does not stand out.',
      `A well accounts for an allele when its donor carries the allele as a main allele, with at least ${RULE.times} times the share of its reads: a well that gave some of its reads has each of its alleles in a far larger share than the well that received them. The donor is marked when one well accounts for at least ${inWords(RULE.accounts)} of the alleles, and for at least ${RULE.alleles}. When several wells account for as many, the well is named whose own alleles are most completely found here.`));
}

/**
 * In the note of a well: how many alleles with few reads the donor has
 * and what stands behind them. For a donor that is marked this is
 * shown; for another it opens on request. `view` is
 * `{ against, rests, change }` of the plate.
 */
export function spillNote(well, model, view = {}) {
  const spill = well.spill;
  if (!spill) return null;
  const few = explained(h('span', {}, `${plural(spill.few, 'allele')} with few reads`), MEANING.few);
  if (!spill.possible) {
    // A donor that is not marked: its alleles with few reads on request.
    if (!spill.rests?.length) return null;
    return h('div', { class: 'spill-note plain' },
      h('p', {}, 'This donor has ', few, ' and is not marked. ',
        h('button', { type: 'button', class: 'quiet', 'aria-expanded': String(Boolean(view.rests)), onclick: () => view.change({ rests: !view.rests }) }, view.rests ? 'Hide them' : 'Show them')),
      view.rests ? [h('h5', {}, 'How a well comes to be marked'), ruleFor(spill, []), restsOn(spill.rests, model, view)] : null);
  }
  // The wells the program names, by the names it gives them.
  const nameOf = (written) => namedWell(model, model.wellNamed(written));
  const sources = spill.from.map(({ donor, alleles }) => ({ donor, alleles, name: nameOf(donor) }));
  const opening = [
    h('h4', {}, `Possible spill-over from ${sources.map((source) => source.name).join(' and ')}`),
    h('p', {}, `Reads of ${sources.length === 1 ? 'that well' : 'those wells'} may have ended up in this one. The mark is a reason to look at the well; it removes nothing from the results.`),
    h('h5', {}, 'Why this well is marked'),
    ruleFor(spill, sources),
    h('p', { class: 'other' }, h('a', { href: GUIDE, target: '_blank', rel: 'noopener' }, 'The rule in the guide'), ', with how often it is right on plates whose spill-over is known.'),
  ];
  if (spill.rests?.length) return h('div', { class: 'spill-note' }, opening, restsOn(spill.rests, model, view));
  // A result written without the table of what the marks rest on: the reported alleles alone.
  const reported = (well.known ?? []).filter((allele) => allele.fewReads).sort((a, b) => (a.allele < b.allele ? -1 : 1));
  return h('div', { class: 'spill-note' }, opening,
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
                ? h('span', { class: 'from' }, arrowIcon(), nameOf(allele.spillFrom), allele.spillFromReads === null ? null : h('span', { class: 'other' }, `${withThousands(allele.spillFromReads)} reads`))
                : h('span', { class: 'other' }, 'no well')))))),
        ]);
}
