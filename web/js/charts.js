// The charts of the page. Bars only: they grow from one baseline, are thin,
// rounded at the data end, and every one answers the pointer with its
// numbers. Text is never in the colour of a series.

import { h, tip } from './dom.js';
import { withThousands } from './tables.js';

/** A legend: `[{ series: 'known', label: 'In the database' }, …]`. */
export function legend(entries) {
  return h('ul', { class: 'chart-legend' }, entries.map((entry) => h('li', {}, h('i', { class: `swatch series-${entry.series}`, 'aria-hidden': 'true' }), entry.label)));
}

/** Round numbers for an axis that reaches `highest`. */
function ticks(highest) {
  if (highest <= 0) return [0];
  const rough = highest / 3;
  const power = 10 ** Math.floor(Math.log10(rough));
  const step = [1, 2, 5, 10].map((m) => m * power).find((s) => s >= rough);
  const list = [];
  for (let value = 0; value <= highest; value += step) list.push(value);
  return list;
}

/**
 * Columns side by side, for many items of one series:
 * `items: [{ label, value, flagged, note }]`.
 */
export function columns(items, { unit, flagNote }) {
  const width = 760;
  const height = 190;
  const left = 46;
  const bottom = 22;
  const top = 16;
  const highest = Math.max(1, ...items.map((item) => item.value));
  const axis = ticks(highest);
  const scale = (value) => ((height - bottom - top) * value) / Math.max(highest, axis[axis.length - 1]);
  const slot = (width - left - 4) / Math.max(1, items.length);
  const thick = Math.max(1.5, Math.min(24, slot - 2));
  const baseline = height - bottom;
  return h('svg', { class: 'chart columns', viewBox: `0 0 ${width} ${height}`, role: 'img', 'aria-label': `${items.length} values, the highest ${withThousands(highest)} ${unit}` },
    axis.map((value) => h('g', {},
      h('line', { class: 'grid', x1: left, x2: width, y1: baseline - scale(value), y2: baseline - scale(value) }),
      h('text', { class: 'tick', x: left - 8, y: baseline - scale(value) + 4, 'text-anchor': 'end' }, withThousands(value)))),
    items.map((item, i) => {
      const x = left + i * slot + (slot - thick) / 2;
      const tall = Math.max(item.value > 0 ? 1.5 : 0, scale(item.value));
      const round = Math.min(4, thick / 2, tall);
      const bar = h('path', {
        class: `bar series-main${item.flagged ? ' flagged' : ''}`,
        d: `M${x} ${baseline}V${baseline - tall + round}q0 ${-round} ${round} ${-round}h${thick - 2 * round}q${round} 0 ${round} ${round}V${baseline}Z`,
      });
      const group = h('g', { class: 'mark' },
        h('rect', { class: 'hit', x: left + i * slot, y: top, width: slot, height: height - bottom - top }),
        bar,
        item.flagged ? h('path', { class: 'mark-low', d: `M${x + thick / 2 - 4} ${baseline - tall - 4}l4 -7l4 7Z` }) : null);
      tip.on(group, () => [h('strong', {}, item.label), h('span', {}, `${withThousands(item.value)} ${unit}`), item.flagged ? h('span', {}, flagNote) : null]);
      return group;
    }),
    h('line', { class: 'axis', x1: left, x2: width, y1: baseline, y2: baseline }));
}

/**
 * Columns along a scale of numbers, such as lengths: one column per
 * class, with the scale written under some of them.
 * `items: [{ label, tick, value, lines }]`: `label` names the class in
 * its note, `tick` is what the scale shows under it, `lines` are the
 * further lines of the note. A value of null leaves the place empty.
 * `write(value)` writes a value of the axis and of the note.
 */
export function along(items, { unit, write = withThousands, highest }) {
  const width = 760;
  const height = 170;
  const left = 54;
  const bottom = 26;
  const top = 12;
  const most = highest ?? Math.max(0, ...items.map((item) => item.value ?? 0));
  const axis = ticks(most > 0 ? most : 1);
  const reach = Math.max(most, axis[axis.length - 1]);
  const scale = (value) => ((height - bottom - top) * value) / reach;
  const slot = (width - left - 4) / Math.max(1, items.length);
  const thick = Math.max(1.5, Math.min(22, slot - 2));
  const baseline = height - bottom;
  // The scale is written under about eight of the columns.
  const every = Math.max(1, Math.ceil(items.length / 8));
  return h('svg', { class: 'chart columns', viewBox: `0 0 ${width} ${height}`, role: 'img', 'aria-label': `${items.length} classes, the highest ${write(most)} ${unit}` },
    axis.map((value) => h('g', {},
      h('line', { class: 'grid', x1: left, x2: width, y1: baseline - scale(value), y2: baseline - scale(value) }),
      h('text', { class: 'tick', x: left - 8, y: baseline - scale(value) + 4, 'text-anchor': 'end' }, write(value)))),
    items.map((item, i) => {
      const x = left + i * slot + (slot - thick) / 2;
      const tall = item.value === null ? 0 : Math.max(item.value > 0 ? 1.5 : 0, scale(item.value));
      const round = Math.min(4, thick / 2, tall);
      const group = h('g', { class: 'mark' },
        h('rect', { class: 'hit', x: left + i * slot, y: top, width: slot, height: height - bottom - top }),
        tall > 0 ? h('path', { class: 'bar series-main', d: `M${x} ${baseline}V${baseline - tall + round}q0 ${-round} ${round} ${-round}h${thick - 2 * round}q${round} 0 ${round} ${round}V${baseline}Z` }) : null,
        i % every === 0 ? h('text', { class: 'tick', x: left + i * slot + slot / 2, y: height - 8, 'text-anchor': 'middle' }, item.tick) : null);
      tip.on(group, () => [h('strong', {}, item.label), h('span', {}, item.value === null ? 'no merged read' : `${write(item.value)} ${unit}`), (item.lines ?? []).map((line) => h('span', {}, line))]);
      return group;
    }),
    h('line', { class: 'axis', x1: left, x2: width, y1: baseline, y2: baseline }));
}

/**
 * Horizontal bars with their labels, one row per item:
 * `rows: [{ label, group, tag, segments: [{ series, value, label }] }]`.
 * A row with several segments is stacked, with a gap between them.
 */
export function bars(rows, { unit, highest }) {
  const most = highest ?? Math.max(1, ...rows.map((row) => row.segments.reduce((sum, s) => sum + s.value, 0)));
  let group = null;
  const list = [];
  for (const row of rows) {
    if (row.group !== undefined && row.group !== group) {
      group = row.group;
      list.push(h('li', { class: 'bar-group' }, group));
    }
    const total = row.segments.reduce((sum, s) => sum + s.value, 0);
    const line = h('li', { class: 'bar-row', tabindex: 0 },
      h('span', { class: 'bar-label' }, row.label, row.tag ? h('span', { class: 'tag-new' }, h('i', { 'aria-hidden': 'true' }), row.tag) : null),
      h('span', { class: 'bar-track' },
        row.segments.filter((s) => s.value > 0).map((s) => h('i', { class: `bar series-${s.series}`, style: `width:${(100 * s.value) / most}%` }))),
      h('span', { class: 'bar-value' }, withThousands(total)));
    tip.on(line, () => [
      h('strong', {}, row.title ?? row.label),
      row.segments.length > 1
        ? row.segments.map((s) => h('span', {}, h('i', { class: `swatch series-${s.series}`, 'aria-hidden': 'true' }), `${s.label}: ${withThousands(s.value)}`))
        : h('span', {}, `${withThousands(total)} ${unit}`),
    ]);
    list.push(line);
  }
  return h('ul', { class: 'chart bars' }, list);
}

/** At most this many items are drawn as a dot each; more become a box. */
export const DOTS_UP_TO = 12;

/** The value below which a share of the sorted numbers lies. */
function quantile(sorted, share) {
  const at = (sorted.length - 1) * share;
  const below = Math.floor(at);
  const above = Math.min(sorted.length - 1, below + 1);
  return sorted[below] + (sorted[above] - sorted[below]) * (at - below);
}

/**
 * How a number is spread over the items of a row, on one line.
 * Up to `DOTS_UP_TO` items: a dot each. More: a box over the middle half
 * of them, with lines out to the lowest and the highest. Either way a
 * tick stands at the median. `items: [{ label, value }]`; `highest` is the
 * end of the scale, shared by the rows of a table so that they compare;
 * `width` is that of the line, for a table with little room.
 */
export function spread(items, { unit, highest, series, width = 240 }) {
  const height = 22;
  const pad = 7;
  const middleLine = height / 2;
  const x = (value) => pad + ((width - 2 * pad) * value) / Math.max(1, highest);
  const sorted = items.map((item) => item.value).sort((a, b) => a - b);
  const [low, high] = [sorted[0], sorted[sorted.length - 1]];
  const middle = median(sorted);
  const tick = items.length > 1 ? h('line', { class: 'median', x1: x(middle), x2: x(middle), y1: 2, y2: height - 2 }) : null;
  const frame = { class: 'chart spread', viewBox: `0 0 ${width} ${height}`, width, height, style: `width:${width}px`, role: 'img',
    'aria-label': `${items.length} donors, from ${withThousands(low)} to ${withThousands(high)} ${unit}` };
  const axis = h('line', { class: 'axis', x1: pad, x2: width - pad, y1: middleLine, y2: middleLine });

  if (items.length <= DOTS_UP_TO) {
    return h('svg', frame, axis,
      // Largest first, so that a dot under another can still be pointed at.
      [...items].sort((a, b) => b.value - a.value).map((item) => {
        const dot = h('g', { class: 'mark' },
          h('circle', { class: 'hit', cx: x(item.value), cy: middleLine, r: 9 }),
          h('circle', { class: `dot series-${series}`, cx: x(item.value), cy: middleLine, r: 4 }));
        tip.on(dot, () => [h('strong', {}, item.label), h('span', {}, `${withThousands(item.value)} ${unit}`)]);
        return dot;
      }),
      tick);
  }

  const [lower, upper] = [quantile(sorted, 0.25), quantile(sorted, 0.75)];
  const box = h('g', { class: 'mark', tabindex: 0 },
    h('rect', { class: 'hit', x: 0, y: 0, width, height }),
    h('line', { class: `whisker series-${series}`, x1: x(low), x2: x(high), y1: middleLine, y2: middleLine }),
    h('line', { class: `whisker series-${series}`, x1: x(low), x2: x(low), y1: middleLine - 4, y2: middleLine + 4 }),
    h('line', { class: `whisker series-${series}`, x1: x(high), x2: x(high), y1: middleLine - 4, y2: middleLine + 4 }),
    h('rect', { class: `box series-${series}`, x: x(lower), y: middleLine - 6, width: Math.max(2, x(upper) - x(lower)), height: 12, rx: 2 }));
  const shown = (value) => (Number.isInteger(value) ? withThousands(value) : value.toFixed(1));
  tip.on(box, () => [
    h('strong', {}, `${items.length} donors`),
    h('span', {}, `Median ${shown(middle)} ${unit}`),
    h('span', {}, `Half of the donors: ${shown(lower)} to ${shown(upper)}`),
    h('span', {}, `Lowest ${shown(low)}, highest ${shown(high)}`),
  ]);
  return h('svg', frame, axis, box, tick);
}

/** The median of a list of numbers. */
export function median(numbers) {
  const sorted = [...numbers].sort((a, b) => a - b);
  const half = Math.floor(sorted.length / 2);
  return sorted.length % 2 ? sorted[half] : (sorted[half - 1] + sorted[half]) / 2;
}
