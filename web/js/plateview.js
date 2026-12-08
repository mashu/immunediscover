// The plate: 96 wells, coloured by a statistic, each opening a note on
// its donor.

import { h, fill, tip } from './dom.js';
import { explained, th } from './explain.js';
import { COLUMNS, ROWS, WELLS, availableMetrics, totals } from './platemodel.js';
import { spillKey, spillLine, spillMarks, spillNote, spillOn } from './spillview.js';
import { withThousands } from './tables.js';

// One hue, light to dark (the steps of the chart palette). On a dark page
// the scale runs the other way, so that "little" stays near the surface.
const RAMP_LIGHT = ['#cce3fd', '#b6d5f8', '#9dc8f7', '#84b9f3', '#6aabf1', '#519ced', '#338ced', '#257de0', '#2370cd', '#1b64be', '#1757ac', '#0f4a96', '#0e3d7e'];
const RAMP_DARK = [...RAMP_LIGHT].reverse().slice(0, 11);

const PITCH = 46;
const RADIUS = 18;
const LEFT = 44;
const TOP = 40;

const dark = () => window.matchMedia('(prefers-color-scheme: dark)').matches;

/** The colour of a share (0 to 1) of the highest value on the plate. */
export function shade(share) {
  const ramp = dark() ? RAMP_DARK : RAMP_LIGHT;
  return ramp[Math.max(0, Math.min(ramp.length - 1, Math.round(share * (ramp.length - 1))))];
}

const shown = (metric, value) => (metric.digits ? value.toFixed(metric.digits) : withThousands(value));

/**
 * `view`:
 *   model     the PlateModel
 *   metric    id of the statistic that colours the wells (or null: the first)
 *   plate     which plate of several (0-based)
 *   selected  number of the well whose note is open
 *   animate   fill the wells in a wave (after a step has finished)
 *   excluded  donor -> the names of the steps at which it is excluded
 *   donorTick(well)  a tick to exclude the donor of a well at the step
 *             that is open, or null
 *   arrows    draw the arrows of possible spill-over (unless false)
 *   against   `{ well, donor }`: for the well of that number, the donor
 *             of the well beside which its alleles with few reads are listed
 *   rests     whether those alleles are listed for a well without a mark
 *   change(patch)  asks for other values of the above
 */
export function plateView(view) {
  const { model } = view;
  const metrics = availableMetrics(model);
  const metric = metrics.find((m) => m.id === view.metric) ?? metrics[metrics.length > 1 && view.preferred ? metrics.findIndex((m) => m.id === view.preferred) : 0] ?? metrics[0] ?? null;
  const plates = model.plates();
  const plate = Math.min(view.plate ?? 0, plates - 1);
  const wells = [...model.wells.values()].filter((well) => well.place.plate === plate);
  const values = metric ? wells.map((well) => metric.value(well)).filter((value) => value !== null) : [];
  const highest = Math.max(0, ...values);
  const plateTotals = totals(model);
  const low = new Set(plateTotals.low.map((well) => well.well));

  const width = LEFT + COLUMNS * PITCH + 18;
  const height = TOP + ROWS * PITCH + 18;
  const byPlace = new Map(wells.map((well) => [well.place.row * COLUMNS + well.place.column, well]));
  // The donors that may hold reads of another well, as the program found them.
  const spills = spillOn(model, plate);
  const marked = new Set(spills.map((spill) => spill.well.well));
  const centre = (well) => [LEFT + well.place.column * PITCH + PITCH / 2, TOP + well.place.row * PITCH + PITCH / 2];

  const circles = [];
  for (let row = 0; row < ROWS; row++) {
    for (let column = 0; column < COLUMNS; column++) {
      const well = byPlace.get(row * COLUMNS + column);
      const cx = LEFT + column * PITCH + PITCH / 2;
      const cy = TOP + row * PITCH + PITCH / 2;
      const value = well && metric ? metric.value(well) : null;
      const name = `${'ABCDEFGH'[row]}${column + 1}`;
      if (!well) {
        circles.push(h('circle', { class: 'well none', cx, cy, r: RADIUS }));
        continue;
      }
      const carriesNew = (well.found ?? []).some((allele) => allele.isNew);
      const isLow = low.has(well.well);
      const outAt = view.excluded?.get(well.donor) ?? null;
      const label = [
        `${name}, ${well.donor ?? `well ${well.well}`}`,
        value === null ? 'nothing known yet' : `${shown(metric, value)} ${metric.unit}`,
        isLow ? 'few reads' : null,
        carriesNew ? 'carries a new sequence' : null,
        marked.has(well.well) ? 'may hold reads of another well' : null,
        outAt ? `excluded after ${outAt.join(', ')}` : null,
      ].filter(Boolean).join(', ');
      const group = h(
        'g',
        {
          class: `well-button${view.selected === well.well ? ' selected' : ''}${outAt ? ' excluded' : ''}`,
          tabindex: 0,
          role: 'button',
          'aria-label': label,
          'aria-pressed': String(view.selected === well.well),
          onclick: () => view.change({ selected: view.selected === well.well ? null : well.well }),
          onkeydown: (event) => {
            if (event.key === 'Enter' || event.key === ' ') {
              event.preventDefault();
              view.change({ selected: view.selected === well.well ? null : well.well });
            }
          },
        },
        h('circle', { class: 'hit', cx, cy, r: PITCH / 2 }),
        h('circle', {
          // Dashed: a well that got no read. A well with reads but, say,
          // no new sequence is a well like the others, only not coloured.
          // Hatched: the donor is excluded. It has no shade then: what the
          // well holds does not go on.
          class: `well ${outAt ? 'out' : well.reads === 0 ? 'zero' : value === null || value === 0 ? 'unknown' : 'filled'}`,
          cx, cy, r: RADIUS,
          fill: outAt || value === null || value === 0 ? null : shade(highest > 0 ? value / highest : 0),
          style: view.animate ? `animation-delay:${(row + column) * 22}ms` : null,
        }),
        // Never colour alone: a mark for few reads, a dot for a new sequence.
        isLow ? h('path', { class: 'mark-low', d: `M${cx - 6} ${cy + 5}L${cx} ${cy - 6}L${cx + 6} ${cy + 5}Z` }) : null,
        carriesNew ? h('circle', { class: 'mark-new', cx: cx + RADIUS * 0.72, cy: cy - RADIUS * 0.72, r: 5 }) : null,
      );
      tip.on(group, () => [
        h('strong', {}, `${name}  ${well.donor ?? ''}`),
        h('span', {}, value === null ? 'Nothing known yet' : `${shown(metric, value)} ${metric.unit}`),
        isLow ? h('span', {}, 'Few reads: the well probably failed') : null,
        marked.has(well.well) ? h('span', {}, 'May hold reads of another well') : null,
        outAt ? h('span', {}, `Excluded after “${outAt.join('”, “')}”`) : null,
      ]);
      circles.push(group);
    }
  }

  const svg = h(
    'svg',
    { class: `plate${view.animate ? ' wave' : ''}`, viewBox: `0 0 ${width} ${height}`, role: 'group', 'aria-label': 'Plate with 96 wells' },
    hatch(),
    // The body of a microplate: one corner is cut, so it cannot be put in the wrong way round.
    h('path', {
      class: 'plate-body',
      d: `M22 6H${width - 14}a8 8 0 0 1 8 8V${height - 14}a8 8 0 0 1 -8 8H14a8 8 0 0 1 -8 -8V22Z`,
    }),
    h('rect', { class: 'plate-deck', x: LEFT - 6, y: TOP - 6, width: COLUMNS * PITCH + 12, height: ROWS * PITCH + 12, rx: 10 }),
    Array.from({ length: COLUMNS }, (_, column) =>
      h('text', { class: 'plate-label', x: LEFT + column * PITCH + PITCH / 2, y: TOP - 14, 'text-anchor': 'middle' }, String(column + 1)),
    ),
    Array.from({ length: ROWS }, (_, row) =>
      h('text', { class: 'plate-label', x: LEFT - 20, y: TOP + row * PITCH + PITCH / 2 + 5, 'text-anchor': 'middle' }, 'ABCDEFGH'[row]),
    ),
    circles,
    spillMarks(spills, { centre, radius: RADIUS, pitch: PITCH, arrows: view.arrows !== false, selected: view.selected ?? null }),
  );

  const anyNew = wells.some((well) => (well.found ?? []).some((allele) => allele.isNew));
  const anyOut = wells.some((well) => view.excluded?.has(well.donor));
  const legend = metric
    ? h(
        'div',
        { class: 'legend' },
        h('span', { class: 'legend-scale' },
          h('span', {}, '0'),
          h('span', { class: 'legend-bar', style: `background:linear-gradient(90deg, ${(dark() ? RAMP_DARK : RAMP_LIGHT).join(',')})` }),
          h('span', {}, shown(metric, highest)),
          h('span', { class: 'legend-unit' }, metric.unit),
        ),
        low.size > 0 ? explained(h('span', { class: 'legend-key' }, h('svg', { viewBox: '0 0 14 14', 'aria-hidden': 'true' }, h('path', { class: 'mark-low', d: 'M1 12L7 1L13 12Z' })), 'few reads'),
          'The well has less than a tenth of the usual number of reads. It probably failed, and its results are weak.') : null,
        anyNew ? explained(h('span', { class: 'legend-key' }, h('svg', { viewBox: '0 0 14 14', 'aria-hidden': 'true' }, h('circle', { class: 'mark-new', cx: 7, cy: 7, r: 5 })), 'new sequence'),
          'The donor of the well carries at least one sequence that is not in the database.') : null,
        anyOut ? explained(h('span', { class: 'legend-key' }, h('svg', { viewBox: '0 0 14 14', 'aria-hidden': 'true' }, hatch(), h('circle', { class: 'well out', cx: 7, cy: 7, r: 5.5 })), 'excluded'),
          'The donor is excluded at a step: the steps after it do not read its rows.') : null,
        spills.length > 0 ? spillKey() : null,
      )
    : null;

  const picker =
    metrics.length > 1
      ? h(
          'div',
          { class: 'segments metric', role: 'radiogroup', 'aria-label': 'Colour the wells by' },
          metrics.map((m) =>
            explained(h('label', {},
              h('input', { type: 'radio', name: 'metric', value: m.id, checked: m === metric, onchange: () => view.change({ metric: m.id }) }),
              h('span', {}, m.label),
            ), m.explain, `Colour the wells by: ${m.label.toLowerCase()}`),
          ),
        )
      : null;

  const heading = metric
    ? h('div', { class: 'plate-head' },
        h('h2', {}, metric.label),
        h('p', {}, metric.explain))
    : h('div', { class: 'plate-head' },
        h('h2', {}, 'The plate'),
        h('p', {}, 'Wells fill in when a step has run. Then colour them by reads, alleles or read quality, and select a well to see its donor.'));

  const several =
    plates > 1
      ? h('div', { class: 'segments', role: 'radiogroup', 'aria-label': 'Plate' },
          Array.from({ length: plates }, (_, i) =>
            h('label', {}, h('input', { type: 'radio', name: 'plate', checked: i === plate, onchange: () => view.change({ plate: i, selected: null }) }), h('span', {}, `Plate ${i + 1}`))))
      : null;

  const selected = view.selected ? model.wells.get(view.selected) : null;
  return h('div', { class: 'plate-view' }, heading, picker, several,
    spillLine(spills, view.arrows !== false, view.change),
    h('div', { class: 'plate-frame' }, svg), legend,
    selected && selected.place.plate === plate ? wellNote(selected, () => view.change({ selected: null }), view.donorTick?.(selected) ?? null, spillNote(selected, model, {
      // The well chosen to hold the alleles against is chosen for this well alone.
      against: view.against?.well === selected.well ? view.against.donor : null,
      rests: view.rests ?? false,
      change: (patch) => view.change('against' in patch ? { against: { well: selected.well, donor: patch.against } } : patch),
    })) : null);
}

/** What is known about one well and its donor. */
/** The fine lines that fill the well of an excluded donor. */
function hatch() {
  return h('defs', {}, h('pattern', { id: 'hatch-out', width: 4.5, height: 4.5, patternUnits: 'userSpaceOnUse', patternTransform: 'rotate(45)' },
    h('rect', { class: 'hatch-ground', width: 4.5, height: 4.5 }),
    h('line', { class: 'hatch-line', x1: 1, y1: 0, x2: 1, y2: 4.5 })));
}

function wellNote(well, close, donorTick = null, spill = null) {
  const numbers = [
    well.reads !== undefined ? ['Reads', withThousands(well.reads)] : null,
    well.known ? ['Known alleles', String(well.known.length)] : null,
    well.found ? ['New sequences', String(well.found.filter((a) => a.isNew).length)] : null,
  ].filter(Boolean);
  const genotype = new Map((well.genotypes ?? []).map((g) => [g.gene, g.genotype]));
  const alleles = [...(well.found ?? well.known ?? [])].sort((a, b) => (a.gene < b.gene ? -1 : a.gene > b.gene ? 1 : (b.reads ?? 0) - (a.reads ?? 0)));
  let lastGene = null;
  const table =
    alleles.length > 0
      ? h('table', { class: 'note-table' },
          h('thead', {}, h('tr', {},
            th('Gene', 'The gene, and under it whether the donor was found with one allele of it (homozygous) or two (heterozygous), once the donors were genotyped.'),
            th('Allele', 'The alleles of the gene reported for this donor; only the part of the name after the star is written.'),
            th('Reads', 'Reads of this donor that show the allele.', { class: 'n' }),
            th('Share', 'The reads of the allele beside those of the allele of the same gene with most reads in this donor: 1 for that allele itself, about 1 for the second of two alleles carried, far less for an error.', { class: 'n' }))),
          h('tbody', {}, alleles.map((allele) => {
            const first = allele.gene !== lastGene;
            lastGene = allele.gene;
            return h('tr', { class: first ? 'first' : null },
              h('td', {}, first ? allele.gene : '', first && genotype.has(allele.gene) ? h('span', { class: 'genotype' }, genotype.get(allele.gene)) : null),
              h('td', {}, h('span', { class: 'allele' }, allele.allele.replace(`${allele.gene}*`, '*')), allele.isNew ? h('span', { class: 'tag-new' }, h('i', { 'aria-hidden': 'true' }), 'new') : null),
              h('td', { class: 'n' }, allele.reads === null ? '' : withThousands(allele.reads)),
              h('td', { class: 'n' }, allele.ratio === null ? '' : allele.ratio.toFixed(2)));
          })))
      : h('p', { class: 'help' }, well.reads === 0 ? 'No read was given to this well.' : 'Run a step that finds alleles to see what this donor carries.');
  return h('aside', { class: 'well-note', 'aria-label': `Well ${well.place.name}` },
    h('header', {},
      h('div', {}, h('h3', {}, well.donor ?? `Well ${well.well}`), h('p', {}, `Well ${well.place.name}, row ${well.well} of the index sheet`)),
      h('button', { type: 'button', class: 'quiet close', onclick: close, 'aria-label': 'Close' }, 'Close')),
    numbers.length > 0 ? h('dl', { class: 'figures' }, numbers.map(([name, value]) => h('div', {}, h('dt', {}, name), h('dd', {}, value)))) : null,
    spill,
    donorTick ? h('p', { class: 'note-tick' }, donorTick) : null,
    // The two indices by which the reads of the well were told from the others.
    well.forward || well.reverse
      ? h('p', { class: 'well-indices' },
          explained(h('span', {}, 'Indices'), 'The index at the start and the index at the end of every read of this well, as the index sheet has them. Reads were given to the well by this pair.'),
          h('code', {}, well.forward ?? '?'), h('span', { 'aria-hidden': 'true' }, '…'), h('code', {}, well.reverse ?? '?'))
      : null,
    table);
}

export { WELLS };
