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

/**
 * How a number is spread over a few items, on one line: a dot per item,
 * a tick at the median. `items: [{ label, value }]`; `highest` is the end
 * of the scale, shared by the lines of a table so that they compare.
 */
export function spread(items, { unit, highest, series }) {
  const width = 170;
  const height = 22;
  const pad = 7;
  const x = (value) => pad + ((width - 2 * pad) * value) / Math.max(1, highest);
  const middle = median(items.map((item) => item.value));
  return h('svg', { class: 'chart spread', viewBox: `0 0 ${width} ${height}`, width, height, role: 'img',
    'aria-label': `${items.length} donors, from ${withThousands(Math.min(...items.map((i) => i.value)))} to ${withThousands(Math.max(...items.map((i) => i.value)))} ${unit}` },
    h('line', { class: 'axis', x1: pad, x2: width - pad, y1: height / 2, y2: height / 2 }),
    // Largest first, so that a dot under another can still be pointed at.
    [...items].sort((a, b) => b.value - a.value).map((item) => {
      const dot = h('g', { class: 'mark' },
        h('circle', { class: 'hit', cx: x(item.value), cy: height / 2, r: 9 }),
        h('circle', { class: `dot series-${series}`, cx: x(item.value), cy: height / 2, r: 4 }));
      tip.on(dot, () => [h('strong', {}, item.label), h('span', {}, `${withThousands(item.value)} ${unit}`)]);
      return dot;
    }),
    items.length > 1 ? h('line', { class: 'median', x1: x(middle), x2: x(middle), y1: 2, y2: height - 2 }) : null);
}

/** The median of a list of numbers. */
export function median(numbers) {
  const sorted = [...numbers].sort((a, b) => a - b);
  const half = Math.floor(sorted.length / 2);
  return sorted.length % 2 ? sorted[half] : (sorted[half - 1] + sorted[half]) / 2;
}
