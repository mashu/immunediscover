// How the two reads of a pair agree, before and after they are merged:
// three figures at a glance, one chart of both reads by cycle that
// answers the pointer, and a curve from which the limit on
// the differences is chosen. Everything is drawn from the tables that
// `preprocess merge-pairs` writes; nothing is counted here.

import { h } from './dom.js';
import { explained } from './explain.js';
import { differencesOf } from './merge.js';
import { pairExamples } from './pairexamples.js';
import { withThousands } from './tables.js';

/** The share of the overlap on which the reads must agree when the field is left empty. */
const USUAL_IDENTITY = 0.9;

const percent = (part, whole, digits = null) => {
  if (!(whole > 0)) return '';
  const value = (100 * part) / whole;
  return `${value.toFixed(digits ?? (value >= 9.95 || value === 0 ? 0 : 1))} %`;
};
const quality = (value) => (value === null || value === undefined ? '–' : String(Math.round(value)));

/** One wrong base in so many, for a quality. */
const oneIn = (q) => `1 wrong base in ${withThousands(Math.round(10 ** (q / 10)))}`;

/**
 * A value of every item, evened out over its neighbours for drawing: the
 * mean over `width` items around it. Items without a value stay without.
 */
function evened(list, of, width) {
  const half = Math.floor(width / 2);
  return list.map((item, at) => {
    const own = of(item);
    if (own === null || own === undefined) return null;
    let [sum, count] = [0, 0];
    for (let near = Math.max(0, at - half); near <= Math.min(list.length - 1, at + half); near += 1) {
      const value = of(list[near]);
      if (value !== null && value !== undefined) { sum += value; count += 1; }
    }
    return sum / count;
  });
}

/** Runs of neighbours that have a value: `[[index, …], …]`. */
function runsOf(values) {
  const runs = [];
  values.forEach((value, at) => {
    if (value === null) return;
    const run = runs[runs.length - 1];
    if (run && run[run.length - 1] === at - 1) run.push(at);
    else runs.push([at]);
  });
  return runs;
}

const point = (x, y) => `${x.toFixed(1)} ${y.toFixed(1)}`;

/** A line through the values, broken where there is none. */
const lineThrough = (values, x, y) => runsOf(values).map((run) => `M${run.map((at) => point(x(at), y(values[at]))).join('L')}`).join('');

/** The area between two rows of values. */
const areaBetween = (low, high, x, y) => runsOf(high).filter((run) => run.length > 1)
  .map((run) => `M${run.map((at) => point(x(at), y(high[at]))).join('L')}L${[...run].reverse().map((at) => point(x(at), y(low[at] ?? 0))).join('L')}Z`).join('');

/** Round steps for an axis that reaches `highest`. */
function steps(highest, about = 4) {
  if (!(highest > 0)) return [0];
  const rough = highest / about;
  const power = 10 ** Math.floor(Math.log10(rough));
  const step = [1, 2, 2.5, 5, 10].map((m) => m * power).find((s) => s >= rough);
  const list = [];
  for (let value = 0; value <= highest + 1e-9; value += step) list.push(Math.round(value * 1000) / 1000);
  return list;
}

/** Round places to name under a chart that runs from `from` to `to`, the first base among them. */
function placeTicks(from, to) {
  const step = steps(to - from, 6)[1] ?? 1;
  const list = from === 1 ? [1] : [];
  for (let value = Math.ceil(from / step) * step; value <= to; value += step) if (value > 0 && value !== 1) list.push(value);
  // The first base is named when the next mark leaves it room.
  return list.length > 1 && list[0] === 1 && list[1] - 1 < step / 3 ? list.slice(1) : list;
}

// ------------------------------------------------------------ at a glance

/** The pairs by the length of the overlap, as a small row of columns. */
function overlapSpark(overlaps) {
  const [width, height] = [260, 54];
  const [first, last] = [overlaps.rows[0].overlap, overlaps.rows[overlaps.rows.length - 1].overlap];
  const wide = [1, 2, 5, 10, 20, 25, 50].find((step) => (last - first + 1) / step <= 44) ?? 100;
  const classes = new Map();
  for (const row of overlaps.rows) {
    const from = wide * Math.floor(row.overlap / wide);
    const of = classes.get(from) ?? { from, merged: 0, leftOut: 0 };
    of.merged += row.merged;
    of.leftOut += row.leftOut;
    classes.set(from, of);
  }
  const list = [...classes.values()];
  const [low, high] = [list[0].from, list[list.length - 1].from + wide];
  const x = (bases) => (width * (bases - low)) / Math.max(1, high - low);
  const most = Math.max(...list.map((of) => of.merged + of.leftOut));
  const tall = (pairs) => ((height - 8) * pairs) / most;
  const thick = Math.max(2, x(low + wide) - 1.5);
  // One line whatever it says, so that pointing at a bar moves nothing.
  const idle = 'Point at a bar for its numbers.';
  const note = h('p', { class: 'spark-note' }, idle);
  const svg = h('svg', { class: 'spark', viewBox: `0 0 ${width} ${height}`, preserveAspectRatio: 'none', role: 'img', 'aria-label': `Pairs by the length of their overlap, from ${first} to ${last} bases` },
    list.map((of) => {
      const group = h('g', { class: 'spark-column' },
        h('rect', { class: 'hit', x: x(of.from), y: 0, width: Math.max(thick, x(of.from + wide) - x(of.from)), height }),
        of.merged > 0 ? h('rect', { class: 'merged', x: x(of.from), y: height - tall(of.merged), width: thick, height: Math.max(1, tall(of.merged)), rx: 1 }) : null,
        of.leftOut > 0 ? h('rect', { class: 'left-out', x: x(of.from), y: height - tall(of.merged + of.leftOut), width: thick, height: Math.max(1, tall(of.leftOut) - (of.merged > 0 ? 1 : 0)), rx: 1 }) : null);
      const said = `${wide === 1 ? of.from : `${of.from} to ${of.from + wide - 1}`} bases: ${withThousands(of.merged)} merged${of.leftOut > 0 ? `, ${withThousands(of.leftOut)} left out` : ''}`;
      group.addEventListener('pointerenter', () => { note.textContent = said; });
      group.addEventListener('pointerleave', () => { note.textContent = idle; });
      return group;
    }),
    h('line', { class: 'median', x1: x(overlaps.median + 0.5), x2: x(overlaps.median + 0.5), y1: 0, y2: height }));
  return [svg, note];
}

/** The three figures over the chart: how long, how different, how settled. */
function glance(overlaps, all, identities) {
  const settled = all.settledByForward + all.settledByReverse;
  const part = (name, count) => (count > 0 ? h('i', { class: name, style: `flex-grow:${count}` }) : null);
  // The pairs whose reads agree at every base are those that the strictest limit would merge.
  const alike = overlaps !== null && identities[0]?.identity === 1 ? identities[0].pairs : null;
  return h('div', { class: 'pair-glance' },
    overlaps === null ? null : h('section', {},
      explained(h('h4', {}, 'Overlap'), 'The bases that both reads of a pair cover: the two read lengths less the length of the fragment. Compare it between plates. A long overlap puts the last, poorest bases of both reads inside it.'),
      h('p', { class: 'big' }, `${overlaps.median}`, h('span', {}, ' bases')),
      h('p', { class: 'small' }, `eight pairs in ten: ${overlaps.low} to ${overlaps.high}`),
      overlapSpark(overlaps),
      h('ul', { class: 'pair-key spark-key' },
        h('li', {}, h('i', { class: 'key pairs-merged', 'aria-hidden': 'true' }), 'merged'),
        h('li', {}, h('i', { class: 'key pairs-left-out', 'aria-hidden': 'true' }), 'left out for their differences, stacked on top'),
        h('li', {}, h('i', { class: 'key median', 'aria-hidden': 'true' }), 'median'))),
    h('section', {},
      explained(h('h4', {}, 'Bases that differ'), 'Of the bases that both reads cover, those at which the two reads show different bases. Every one is a reading error of one of the two reads, or of both.'),
      h('p', { class: 'big' }, percent(all.differing, all.readTwice)),
      h('p', { class: 'small' }, all.differing === 0 ? 'the reads agree wherever both have a base' : `1 base in ${withThousands(Math.round(all.readTwice / all.differing))} of the overlap`),
      alike === null || all.differing === 0 ? null : h('p', { class: 'small' }, `${percent(overlaps.pairs - alike, overlaps.pairs)} of the pairs differ at one base or more`)),
    all.differing === 0 ? null : h('section', {},
      explained(h('h4', {}, 'Differences settled'), 'At a base where the reads differ, the one of higher quality is kept. The difference is settled when one read is so much surer than the other that the kept base is wrong in fewer than 1 case in 100. It stays unsure when both bases are poor, or when both are sure of different things: the kept base is then partly a guess, and its low quality goes into the expected errors of the merged read.'),
      h('p', { class: 'big' }, percent(settled, all.differing)),
      h('div', { class: 'meter', role: 'img', 'aria-label': `Settled by the forward read ${percent(all.settledByForward, all.differing)}, by the reverse read ${percent(all.settledByReverse, all.differing)}, unsure ${percent(all.unsure, all.differing)}` },
        part('forward', all.settledByForward), part('reverse', all.settledByReverse), part('unsure', all.unsure)),
      h('ul', { class: 'meter-key' },
        h('li', {}, h('i', { class: 'forward' }), `R1 kept ${percent(all.settledByForward, all.differing)}`),
        h('li', {}, h('i', { class: 'reverse' }), `R2 kept ${percent(all.settledByReverse, all.differing)}`),
        h('li', {}, h('i', { class: 'unsure' }), `unsure ${percent(all.unsure, all.differing)}`)),
      h('p', { class: 'small' }, `mean quality where they differ: R1 base ${quality(all.forwardQuality)}, R2 base ${quality(all.reverseQuality)}`)));
}

// ------------------------------------------------------- along the read

const WIDTH = 1000;
const LEFT = 46;
const RIGHT = 104;
const LAYOUT = { pair: [24, 76], quality: [114, 304] };
// The differences are drawn as three rows of their own, each from zero.
const ROWS_TOP = 388;
const ROW_TALL = 62;
const ROW_GAP = 34;
const HEIGHT = ROWS_TOP + 3 * ROW_TALL + 2 * ROW_GAP + 46;

/**
 * The three things that can be said of a base at which the two reads
 * differ, in the order they are drawn. A difference that one read
 * settles is counted at the cycle of the read that made the error,
 * because that is the cycle it is owed to; an unsure one at the cycle
 * of the forward read. `of` and `twice` take a place of the chart: the
 * differences of the kind there, and the bases read twice they are a
 * share of.
 */
const KINDS = [
  { name: 'forward', label: 'R1 is kept: R2 made the error', by: 'reverse', of: (place) => place.reverse.lost, twice: (place) => place.reverse.readTwice },
  { name: 'reverse', label: 'R2 is kept: R1 made the error', by: 'forward', of: (place) => place.forward.lost, twice: (place) => place.forward.readTwice },
  { name: 'unsure', label: 'Unsure: neither read is clearly right', by: 'forward', of: (place) => place.forward.differing - place.forward.kept - place.forward.lost, twice: (place) => place.forward.readTwice },
];
const TOP_QUALITY = 42;

/** What a read shows at a cycle it has no base at. */
const NO_BASE = { reads: 0, mean: null, p10: null, p25: null, median: null, p75: null, p90: null, readTwice: 0, differing: 0, kept: 0, lost: 0, differingQuality: null };

/**
 * Both reads in one chart that answers the pointer: where the reads
 * lie, the quality of each and of the merged read, and under it how
 * many pairs differ at a base and what becomes of the difference.
 *
 * Each read is drawn by its own cycle, R1 from the left and R2 from the
 * right, as the two lie in a merged read of `typical` length. Quality
 * depends on the cycle, so the curves are the same whatever the length
 * of a fragment; how the reads lie on each other is exact for fragments
 * of typical length. `cycles` are the two reads by cycle, `profile` the
 * merged reads.
 */
function alongTheReads(cycles, profile, typical) {
  // The places of a merged read of typical length: cycle `p` of R1, and
  // cycle `typical - p + 1` of R2, which is read from the other end.
  const places = Array.from({ length: typical }, (_, at) => ({
    position: at + 1,
    forward: cycles[at]?.forward ?? NO_BASE,
    reverse: cycles[typical - 1 - at]?.reverse ?? NO_BASE,
    reverseCycle: typical - at,
  }));
  const last = typical;
  const mostOf = { forward: Math.max(...cycles.map((cycle) => cycle.forward.reads)), reverse: Math.max(...cycles.map((cycle) => cycle.reverse.reads)) };
  // A read is drawn in full where at least a fifth of its reads have a
  // base, and a kind of difference where at least a fifth of the bases
  // read twice are: what a few pairs show says little of the run.
  const FEW = 0.2;
  // How far each read reaches in most pairs, and where both have a base.
  const lastOf = (name) => [...cycles].reverse().find((cycle) => cycle[name].reads >= mostOf[name] / 2)?.cycle ?? 1;
  const [forwardEnd, reverseEnd] = [Math.min(typical, lastOf('forward')), lastOf('reverse')];
  const both = typical - reverseEnd + 1 <= forwardEnd ? [Math.max(1, typical - reverseEnd + 1), forwardEnd] : null;
  const enoughOf = Object.fromEntries(KINDS.map((kind) => [kind.name, Math.max(10, FEW * Math.max(...places.map(kind.twice)))]));
  const merged = new Map(profile.map((place) => [place.position, place]));
  const state = { zoom: 'read', shown: { forward: true, reverse: true, merged: profile.length > 0 } };

  const host = h('div', { class: 'pair-chart' });
  const readout = h('div', { class: 'pair-readout', 'aria-live': 'off' });
  // The readout keeps its size whatever it says: a cell for each read,
  // for the merged read and for the differences, each of three lines
  // that are cut short before they wrap. With no base pointed at, the
  // cells are there but empty, under a line that says what to do.
  const cell = (name, head, value = '', lines = []) => h('div', { class: `value ${name}` },
    h('span', { class: 'head' }, name === 'differ' ? null : h('i', {}), h('b', {}, head), value ? ` ${value}` : null),
    h('small', {}, lines[0] ?? ''),
    h('small', {}, lines[1] ?? ''));
  const cells = (...list) => {
    readout.replaceChildren(
      h('span', { class: 'hint' }, 'Point at the chart to read a base: where it stands in each read, its quality there, and how often the two reads differ.'),
      ...list.filter(Boolean));
  };
  const idle = () => {
    readout.classList.add('idle');
    cells(cell('forward', 'R1'), cell('reverse', 'R2'), profile.length > 0 ? cell('merged', 'Merged') : null, cell('differ', 'The reads differ'));
  };

  // Where the differences of a kind lie: the cycles between which eight in ten of them fall.
  const differing = cycles.reduce((sum, cycle) => sum + cycle.forward.differing, 0);
  const shareSaid = (kind) => {
    const counts = cycles.map((cycle) => ({ cycle: cycle.cycle, count: kind.of(cycle) }));
    const count = counts.reduce((sum, one) => sum + one.count, 0);
    if (differing === 0) return '';
    const at = (share) => {
      let seen = 0;
      return counts.find((one) => (seen += one.count) >= share * count).cycle;
    };
    const where = count < 20 ? '' : `, mostly base ${at(0.1)} to ${at(0.9)} of ${kind.by === 'forward' ? 'R1' : 'R2'}`;
    return `${percent(count, differing)} of the differences${where}`;
  };

  const draw = () => {
    const margin = both ? Math.max(8, Math.round((both[1] - both[0]) * 0.08)) : 0;
    const [from, to] = state.zoom === 'overlap' && both ? [Math.max(1, both[0] - margin), Math.min(last, both[1] + margin)] : [1, last];
    const seen = places.filter((place) => place.position >= from && place.position <= to);
    const x = (at) => LEFT + ((WIDTH - LEFT - RIGHT) * (seen[at].position - from)) / Math.max(1, to - from);
    const xOf = (position) => LEFT + ((WIDTH - LEFT - RIGHT) * (position - from)) / Math.max(1, to - from);
    const [qTop, qBase] = LAYOUT.quality;
    const yq = (value) => qBase - ((qBase - qTop) * Math.min(Math.max(value, 0), TOP_QUALITY)) / TOP_QUALITY;

    // The quality of a read: its median as a line, half of the reads as a band.
    const even = Math.max(1, Math.round(seen.length / 120)) * 2 + 1;
    const read = (name) => {
      const of = (place) => place[name];
      const median = evened(seen, (place) => (of(place).reads > 0 ? of(place).median : null), even);
      // In full where many reads have a base; faint where few do, and one place into the full part so that the line does not break.
      const many = seen.map((place) => of(place).reads >= FEW * mostOf[name]);
      const full = (values) => values.map((value, at) => (many[at] ? value : null));
      return {
        median,
        strong: full(median),
        faint: median.map((value, at) => (!many[at] || many[at - 1] === false || many[at + 1] === false ? value : null)),
        low: full(evened(seen, (place) => (of(place).reads > 0 ? of(place).p25 : null), even)),
        high: full(evened(seen, (place) => (of(place).reads > 0 ? of(place).p75 : null), even)),
      };
    };
    const [forward, reverse] = [read('forward'), read('reverse')];
    const ofMerged = (what) => evened(seen, (place) => merged.get(place.position)?.[what] ?? null, even);
    const [mergedLine, mergedLow, mergedHigh] = [ofMerged('median'), ofMerged('p25'), ofMerged('p75')];

    // The bases that differ, as shares of those read twice at the same
    // cycle: one row for each kind of difference, so that its height
    // is read from its own zero. The three rows have one scale, that
    // of the highest, so that a row twice as high is twice as frequent.
    const shares = KINDS.map((kind) => evened(seen, (place) => (kind.twice(place) >= enoughOf[kind.name] ? (100 * kind.of(place)) / kind.twice(place) : null), Math.min(even, 5)));
    const highest = Math.max(0.1, ...shares.flat().filter((value) => value !== null));
    // The scale ends at the first round share above the highest point,
    // with a line at every round share under it.
    const step = steps(highest, 3)[1];
    const lines = Array.from({ length: Math.ceil(highest / step - 1e-9) }, (_, at) => Math.round((at + 1) * step * 1000) / 1000);
    const reach = lines[lines.length - 1];
    const rows = KINDS.map((kind, at) => {
      const top = ROWS_TOP + at * (ROW_TALL + ROW_GAP);
      return { ...kind, top, base: top + ROW_TALL, values: shares[at], reach };
    });
    const yOf = (row) => (value) => row.base - (ROW_TALL * Math.min(value, row.reach)) / row.reach;
    const dBase = rows[rows.length - 1].base;

    const [pTop] = LAYOUT.pair;
    const clip = (position) => Math.min(Math.max(xOf(position), LEFT), WIDTH - RIGHT);
    // Each read as a strip over its cycles: pale as high as the share
    // of its reads that have a base at a cycle, and solid as high as
    // the share whose base the other read shows too. The solid part is
    // where the overlap lies, over the fragments of every length.
    const STRIP = 20;
    const strip = (name, label, base) => {
      const high = (count) => seen.map((place) => (count(place[name]) > 0 ? base - Math.max(0.5, (STRIP * count(place[name])) / mostOf[name]) : null));
      const floor = (count) => seen.map((place) => (count(place[name]) > 0 ? base : null));
      return h('g', { class: `read-ribbon ${name}` },
        h('text', { class: 'read-name', x: LEFT - 8, y: base - 5, 'text-anchor': 'end' }, label),
        [['has', (read) => read.reads], ['twice', (read) => read.readTwice]].map(([kind, count]) =>
          h('path', { class: kind, d: areaBetween(high(count), floor(count), x, (value) => value) })));
    };

    const cross = h('line', { class: 'cross', y1: qTop, y2: dBase, x1: 0, x2: 0 });
    const dots = { forward: h('circle', { class: 'dot forward', r: 4 }), reverse: h('circle', { class: 'dot reverse', r: 4 }), merged: h('circle', { class: 'dot merged', r: 3.5 }) };
    const rowDots = rows.map((row) => h('circle', { class: `dot ${row.name}`, r: 3.5 }));
    const marks = h('g', { class: 'pointed', visibility: 'hidden' }, cross, Object.values(dots), rowDots);

    const svg = h('svg', { class: 'pair-svg', viewBox: `0 0 ${WIDTH} ${HEIGHT}`, role: 'img', 'aria-label': `The quality of the forward read from its first base at the left, of the reverse read from its first base at the right, and of the merged read, base ${from} to ${to} of a merged read of ${typical} bases; under it three rows: the share of the bases read twice at which the reads differ with the forward base kept, with the reverse base kept, and unsure` },
      h('defs', {},
        h('linearGradient', { id: 'pair-forward', x1: 0, x2: 0, y1: 0, y2: 1 }, h('stop', { offset: '0%', class: 'stop forward strong' }), h('stop', { offset: '100%', class: 'stop forward weak' })),
        h('linearGradient', { id: 'pair-reverse', x1: 0, x2: 0, y1: 0, y2: 1 }, h('stop', { offset: '0%', class: 'stop reverse strong' }), h('stop', { offset: '100%', class: 'stop reverse weak' })),
        h('linearGradient', { id: 'pair-unsure', x1: 0, x2: 0, y1: 0, y2: 1 }, h('stop', { offset: '0%', class: 'stop unsure strong' }), h('stop', { offset: '100%', class: 'stop unsure weak' }))),
      // Where most pairs have a base of both reads.
      both && clip(both[1]) - clip(both[0]) > 1 ? h('g', {},
        h('rect', { class: 'both', x: clip(both[0]), y: qTop - 14, width: clip(both[1]) - clip(both[0]), height: dBase - qTop + 14, rx: 6 }),
        h('text', { class: 'both-name', x: (clip(both[0]) + clip(both[1])) / 2, y: qTop - 19, 'text-anchor': 'middle' }, `both reads: base ${both[0]} to ${both[1]}`)) : null,
      // R2 lies above R1 and carries its own cycles, counted from the right.
      placeTicks(Math.max(1, typical - to + 1), Math.min(reverseEnd, typical - from + 1)).map((cycle) => h('g', {},
        h('line', { class: 'axis', x1: xOf(typical - cycle + 1), x2: xOf(typical - cycle + 1), y1: pTop - 3, y2: pTop + 1 }),
        h('text', { class: 'tick', x: xOf(typical - cycle + 1), y: pTop - 7, 'text-anchor': 'middle' }, String(cycle)))),
      h('text', { class: 'tick meaning', x: WIDTH - RIGHT + 8, y: pTop - 7 }, 'base of R2'),
      strip('reverse', 'R2', pTop + 24),
      strip('forward', 'R1', pTop + 50),
      h('text', { class: 'tick meaning', x: WIDTH - RIGHT + 8, y: pTop + 18 }, 'pale: has a base'),
      h('text', { class: 'tick meaning', x: WIDTH - RIGHT + 8, y: pTop + 31 }, 'solid: read by'),
      h('text', { class: 'tick meaning', x: WIDTH - RIGHT + 8, y: pTop + 44 }, 'both reads'),
      // Quality.
      h('text', { class: 'row-name', x: LEFT, y: qTop - 19 }, 'Quality of a base'),
      [10, 20, 30, 40].map((value) => h('g', {},
        h('line', { class: 'grid', x1: LEFT, x2: WIDTH - RIGHT, y1: yq(value), y2: yq(value) }),
        h('text', { class: 'tick', x: LEFT - 8, y: yq(value) + 4, 'text-anchor': 'end' }, String(value)),
        h('text', { class: 'tick meaning', x: WIDTH - RIGHT + 8, y: yq(value) + 4 }, `1 in ${withThousands(10 ** (value / 10))} wrong`))),
      // The band of the merged read lies under those of the reads: outside the overlap it is the band of the one read there.
      state.shown.merged ? h('path', { class: 'band merged', d: areaBetween(mergedLow, mergedHigh, x, yq) }) : null,
      [['forward', forward], ['reverse', reverse]].map(([name, of]) => (state.shown[name] ? [
        h('path', { class: `band ${name}`, d: areaBetween(of.low, of.high, x, yq) }),
        h('path', { class: `curve ${name} faint`, d: lineThrough(of.faint, x, yq) }),
        h('path', { class: `curve ${name}`, d: lineThrough(of.strong, x, yq) }),
      ] : null)),
      state.shown.merged ? h('path', { class: 'curve merged', d: lineThrough(mergedLine, x, yq) }) : null,
      // Differences: a heading, then a row for each kind.
      h('text', { class: 'row-name', x: LEFT, y: ROWS_TOP - 40 }, 'Where the two reads show different bases'),
      h('text', { class: 'tick', x: LEFT, y: ROWS_TOP - 25 }, 'Share of the bases read twice that differ. The three rows have the same scale, so their heights compare.'),
      rows.map((row) => {
        const y = yOf(row);
        const zero = row.values.map((value) => (value === null ? null : 0));
        return h('g', { class: `kind ${row.name}` },
          h('rect', { class: 'swatch', x: LEFT, y: row.top - 16, width: 9, height: 9, rx: 2 }),
          h('text', { class: 'kind-name', x: LEFT + 15, y: row.top - 8 }, row.label),
          h('text', { class: 'tick', x: WIDTH - RIGHT, y: row.top - 8, 'text-anchor': 'end' }, shareSaid(row)),
          lines.map((value) => h('g', {},
            h('line', { class: 'grid', x1: LEFT, x2: WIDTH - RIGHT, y1: y(value), y2: y(value) }),
            h('text', { class: 'tick', x: LEFT - 8, y: y(value) + 4, 'text-anchor': 'end' }, `${value} %`))),
          h('text', { class: 'tick', x: LEFT - 8, y: row.base + 4, 'text-anchor': 'end' }, '0'),
          h('path', { class: 'fill', d: areaBetween(zero, row.values, x, y) }),
          h('path', { class: 'curve', d: lineThrough(row.values, x, y) }),
          h('line', { class: 'axis', x1: LEFT, x2: WIDTH - RIGHT, y1: row.base, y2: row.base }));
      }),
      placeTicks(from, to).map((value) => h('text', { class: 'tick', x: xOf(value), y: dBase + 17, 'text-anchor': 'middle' }, String(value))),
      h('text', { class: 'axis-title', x: (LEFT + WIDTH - RIGHT) / 2, y: HEIGHT - 6, 'text-anchor': 'middle' }, `Base of R1: the position in a merged read of typical length (${withThousands(typical)} bases)`),
      marks);

    // The pointer reads one base: a line through both parts, and the numbers above.
    const pointAt = (event) => {
      const box = svg.getBoundingClientRect();
      const across = ((event.clientX - box.left) / box.width) * WIDTH;
      if (across < LEFT - 4 || across > WIDTH - RIGHT + 4) { leave(); return; }
      const at = Math.min(seen.length - 1, Math.max(0, Math.round(((across - LEFT) / (WIDTH - LEFT - RIGHT)) * (to - from))));
      const place = seen[at];
      marks.setAttribute('visibility', 'visible');
      cross.setAttribute('x1', x(at));
      cross.setAttribute('x2', x(at));
      const dot = (name, value) => {
        const shown = state.shown[name] && value !== null && value !== undefined;
        dots[name].setAttribute('visibility', shown ? 'inherit' : 'hidden');
        if (shown) { dots[name].setAttribute('cx', x(at)); dots[name].setAttribute('cy', yq(value)); }
      };
      dot('forward', forward.median[at]);
      dot('reverse', reverse.median[at]);
      dot('merged', mergedLine[at]);
      rows.forEach((row, n) => {
        const value = row.values[at];
        rowDots[n].setAttribute('visibility', value === null ? 'hidden' : 'inherit');
        if (value !== null) { rowDots[n].setAttribute('cx', x(at)); rowDots[n].setAttribute('cy', yOf(row)(value)); }
      });
      const middleHalf = (of) => (of.p25 === of.p75 ? `half of the reads at ${quality(of.p25)}` : `half of the reads ${quality(of.p25)} to ${quality(of.p75)}`);
      const of = (name, label, cycle, read) => (read.reads === 0 ? cell(name, `${label} base ${cycle}`, 'no base') : cell(name, `${label} base ${cycle}`, `quality ${quality(read.median)}`, [
        middleHalf(read),
        read.reads >= FEW * mostOf[name] ? `read by both reads in ${percent(read.readTwice, read.reads)}` : `a base in only ${percent(read.reads, mostOf[name])} of the reads`,
      ]));
      const after = merged.get(place.position);
      const share = (kind) => (kind.twice(place) > 0 ? percent(kind.of(place), kind.twice(place), 10 * kind.of(place) >= kind.twice(place) ? 0 : 1) : null);
      const [byForward, byReverse, unsure] = KINDS.map(share);
      const settled = [byForward === null ? null : `R1 kept ${byForward}`, byReverse === null ? null : `R2 kept ${byReverse}`].filter(Boolean).join(', ');
      readout.classList.remove('idle');
      cells(
        of('forward', 'R1', place.position, place.forward),
        of('reverse', 'R2', place.reverseCycle, place.reverse),
        profile.length === 0 ? null : after ? cell('merged', `Merged, base ${place.position}`, `quality ${quality(after.median)}`, [middleHalf(after)])
          : cell('merged', `Merged, base ${place.position}`, 'none this long'),
        settled === '' ? cell('differ', 'The reads differ', '', ['one read only at this base']) : cell('differ', 'The reads differ', '', [settled, unsure === null ? '' : `unsure ${unsure}`]));
    };
    const leave = () => { marks.setAttribute('visibility', 'hidden'); idle(); };
    svg.addEventListener('pointermove', pointAt);
    svg.addEventListener('pointerdown', pointAt);
    svg.addEventListener('pointerleave', leave);
    host.replaceChildren(svg);
    idle();
  };

  const choice = (name, label, pressed, press) => h('button', { type: 'button', class: `curve-toggle ${name}`, 'aria-pressed': String(pressed), onclick: press }, h('i', { 'aria-hidden': 'true' }), label);
  const controls = h('div', { class: 'pair-controls' });
  const drawControls = () => {
    controls.replaceChildren(
      h('div', { class: 'toggles', role: 'group', 'aria-label': 'Curves shown' },
        ['forward', 'reverse', 'merged'].filter((name) => name !== 'merged' || profile.length > 0).map((name) => choice(name, { forward: 'R1', reverse: 'R2', merged: 'Merged read' }[name], state.shown[name], () => {
          state.shown[name] = !state.shown[name];
          drawControls();
          draw();
        }))),
      both ? h('div', { class: 'segments', role: 'group', 'aria-label': 'Part of the read shown' },
        [['read', 'Whole read'], ['overlap', 'Overlap']].map(([id, label]) => h('button', { type: 'button', 'aria-pressed': String(state.zoom === id), onclick: () => { state.zoom = id; drawControls(); draw(); } }, label))) : null);
  };
  drawControls();
  draw();
  return h('section', { class: 'pair-card' },
    h('header', {},
      h('div', {},
        h('h3', {}, 'The two reads, each from its first base'),
        h('p', {}, `R1 runs from the left and R2 from the right, as they lie in a merged read of typical length (${withThousands(typical)} bases). Under it: how often the two reads show different bases, in three rows by what becomes of the difference.`)),
      controls),
    readout,
    // What is drawn, in the colours it is drawn in, right above the chart.
    h('div', { class: 'chart-key' },
      h('h4', {}, 'What the chart shows'),
      h('ul', { class: 'pair-key drawn', 'aria-label': 'What the chart shows' },
        h('li', {}, h('span', { class: 'swatches', 'aria-hidden': 'true' }, h('i', { class: 'key line forward' }), h('i', { class: 'key line reverse' }), profile.length > 0 ? h('i', { class: 'key dashed' }) : null),
          h('span', {}, h('b', {}, 'Lines'), ` the median quality of a base in R1 (blue)${profile.length > 0 ? ', in R2 (orange) and, dashed, in the merged read (green)' : ' and in R2 (orange)'}: half of the reads are surer at that base, half less sure`)),
        h('li', {}, h('span', { class: 'swatches', 'aria-hidden': 'true' }, h('i', { class: 'key band forward' }), h('i', { class: 'key band reverse' }), profile.length > 0 ? h('i', { class: 'key band merged' }) : null),
          h('span', {}, h('b', {}, 'Coloured bands'), ' around a line: the middle half of the reads. A quarter of the reads lie under the band, a quarter above it')),
        both ? h('li', {}, h('span', { class: 'swatches', 'aria-hidden': 'true' }, h('i', { class: 'key both' })),
          h('span', {}, h('b', {}, 'Grey area'), ' the bases that both reads have in a merged read of typical length: the overlap')) : null,
        h('li', {}, h('span', { class: 'swatches', 'aria-hidden': 'true' }, h('i', { class: 'key strip pale' }), h('i', { class: 'key strip solid' })),
          h('span', {}, h('b', {}, 'Strips at the top'), ' how many of the reads reach a base: pale, the reads that have it; solid, those in which the other read has it too')),
        h('li', {}, h('span', { class: 'swatches', 'aria-hidden': 'true' }, h('i', { class: 'key dotted' })),
          h('span', {}, h('b', {}, 'Dotted line'), ' fewer than a fifth of the reads have a base there')),
        h('li', {}, h('span', { class: 'swatches', 'aria-hidden': 'true' }, h('i', { class: 'key rows' })),
          h('span', {}, h('b', {}, 'Three rows below'), ' how often the two reads show different bases, by what becomes of the difference; they are explained under the chart')))),
    host,
    h('ul', { class: 'pair-reading' },
      h('li', { class: 'plain' }, h('b', {}, 'How the reads are laid out.'), ' The sequencer reads one base after the other, and the later a base is read, the less sure it is. Each read is therefore drawn from its own first base: R1 from the first base of the fragment, R2 from its last. Drawn like this, the curves are the same whatever the length of a fragment. The two reads are set apart as they lie in a merged read of typical length; in a shorter or longer fragment they lie closer together or further apart by the difference. The strip of a read says how many of its reads cover a base: pale for the reads that are long enough to have it, solid for those in which the other read shows that base too. The solid part is where the overlap lies in this run, over the fragments of every length: where it rises slowly, the fragments differ in length.'),
      h('li', {}, h('i', { class: 'forward' }), h('b', {}, 'R1 is kept.'), ' The R1 base is far surer than the R2 base, so R2 made the error. The kept base is wrong in fewer than 1 case in 100: nothing is lost. The row follows the bases of R2, whose error it is.'),
      h('li', {}, h('i', { class: 'reverse' }), h('b', {}, 'R2 is kept.'), ' The same the other way round: R1 made the error, and the R2 base can be trusted. The row follows the bases of R1.'),
      h('li', {}, h('i', { class: 'unsure' }), h('b', {}, 'Unsure.'), ' Both bases are poor, or both are sure of different things. The better one is still kept, but it may be the wrong one. These are the uncertain bases that go into the merged reads; a high row here means the merged reads are less sure at those positions.'),
      h('li', { class: 'aside' }, `A quality of 20 means ${oneIn(20)}, 30 means ${oneIn(30)}.`)));
}

// -------------------------------------------------------------- the limit

/**
 * How many pairs the share of the overlap would merge as the only
 * limit, as a curve with a handle: move it to a share, and merge again
 * with it. `used` is what this run was set to; `again(identity)` runs
 * the step with that share alone.
 */
function limitChooser(identities, outcomes, used, again) {
  const pairs = outcomes.pairs;
  const [width, height, left, right, top, base] = [1000, 230, 46, 104, 20, 180];
  const every = [...identities].sort((a, b) => b.identity - a.identity);
  // The curve is drawn down to a little past the share at which nearly every pair is merged: beyond it nothing changes.
  const flat = every.find((row) => row.merges >= 0.999 * every[every.length - 1].merges).identity;
  const shown = Math.max(every[every.length - 1].identity, Math.min(0.8, Math.floor((flat - 0.06) * 20) / 20));
  const rows = every.filter((row) => row.identity >= shown - 1e-9);
  const [strict, lenient] = [rows[0].identity, rows[rows.length - 1].identity];
  const x = (identity) => left + ((width - left - right) * (strict - identity)) / (strict - lenient);
  const y = (share) => base - (base - top) * share;
  const shareOf = (row) => row.merges / pairs;
  const start = [0.9, 0.85, 0.8, 0.75, 0.7].find((identity) => shareOf(rows.find((row) => Math.abs(row.identity - identity) < 1e-9) ?? rows[0]) >= 0.9) ?? 0.8;
  // The handle stands at the share of the run, unless a number of differing bases was its limit too.
  const state = { identity: used.differences === null ? used.identity ?? USUAL_IDENTITY : start };
  const nearest = (identity) => rows.reduce((best, row) => (Math.abs(row.identity - identity) < Math.abs(best.identity - identity) ? row : best), rows[0]);

  const handle = h('g', { class: 'handle' }, h('line', { y1: top - 6, y2: base }), h('circle', { r: 6 }));
  const said = h('p', { class: 'limit-said' });
  const button = h('button', { type: 'button', class: 'primary' });
  const slider = h('input', { type: 'range', min: Math.round(100 * lenient), max: Math.round(100 * strict), step: 1, 'aria-label': 'Min identity, in per cent of the overlap' });
  // The slider runs from strict at the left to lenient at the right, as the curve does.
  slider.style.direction = 'rtl';
  const set = (identity) => {
    const row = nearest(identity);
    state.identity = row.identity;
    slider.value = String(Math.round(100 * row.identity));
    handle.setAttribute('transform', `translate(${x(row.identity).toFixed(1)} 0)`);
    handle.querySelector('circle').setAttribute('cy', y(shareOf(row)));
    const gain = row.merges - outcomes.merged;
    said.replaceChildren(
      h('b', {}, `Min identity ${row.identity.toFixed(2)}`), ' alone would merge ',
      h('b', {}, percent(row.merges, pairs)), ` of the pairs (${withThousands(row.merges)})`,
      gain > 0 ? `: ${withThousands(gain)} more than this run.` : gain < 0 ? `: ${withThousands(-gain)} fewer than this run.` : ': as many as this run.');
    button.textContent = `Merge again with Min identity ${row.identity.toFixed(2)}`;
  };
  slider.addEventListener('input', () => set(Number(slider.value) / 100));
  // The share alone: the limit on the number of differing bases is taken out.
  button.addEventListener('click', () => again({ 'min-identity': state.identity.toFixed(2), 'max-differences': '' }));

  const curve = rows.map((row) => point(x(row.identity), y(shareOf(row)))).join('L');
  const svg = h('svg', { class: 'limit-svg', viewBox: `0 0 ${width} ${height}`, role: 'img', 'aria-label': `Share of the pairs that agree on at least a share of their overlap, from ${strict} to ${lenient}` },
    h('defs', {}, h('linearGradient', { id: 'limit-fill', x1: 0, x2: 0, y1: 0, y2: 1 }, h('stop', { offset: '0%', class: 'stop forward strong' }), h('stop', { offset: '100%', class: 'stop forward weak' }))),
    [0, 0.25, 0.5, 0.75, 1].map((share) => h('g', {},
      h('line', { class: 'grid', x1: left, x2: width - right, y1: y(share), y2: y(share) }),
      h('text', { class: 'tick', x: left - 8, y: y(share) + 4, 'text-anchor': 'end' }, `${100 * share} %`))),
    h('path', { class: 'fill', d: `M${point(x(strict), y(0))}L${curve}L${point(x(lenient), y(0))}Z` }),
    h('path', { class: 'curve forward', d: `M${curve}` }),
    // What this run merged, with the limits it had.
    h('line', { class: 'now', x1: left, x2: width - right, y1: y(outcomes.merged / pairs), y2: y(outcomes.merged / pairs) }),
    h('text', { class: 'tick meaning', x: width - right + 8, y: y(outcomes.merged / pairs) + 4 }, `this run: ${percent(outcomes.merged, pairs)}`),
    h('line', { class: 'axis', x1: left, x2: width - right, y1: base, y2: base }),
    rows.filter((row) => Math.round(100 * row.identity) % 5 === 0).map((row) => h('g', {},
      h('line', { class: 'axis', x1: x(row.identity), x2: x(row.identity), y1: base, y2: base + 4 }),
      h('text', { class: 'tick', x: x(row.identity), y: base + 17, 'text-anchor': 'middle' }, row.identity.toFixed(2)))),
    h('text', { class: 'axis-title', x: left, y: height - 6 }, 'strict: the reads must agree at every base'),
    h('text', { class: 'axis-title', x: width - right, y: height - 6, 'text-anchor': 'end' }, 'lenient'),
    handle);
  const pick = (event) => {
    if (event.type === 'pointermove' && event.buttons === 0) return;
    const box = svg.getBoundingClientRect();
    const across = ((event.clientX - box.left) / box.width) * width;
    set(strict - ((Math.min(Math.max(across, left), width - right) - left) / (width - left - right)) * (strict - lenient));
  };
  svg.addEventListener('pointerdown', pick);
  svg.addEventListener('pointermove', pick);
  set(state.identity);

  // With both limits a pair must pass both, and the number of differing
  // bases is the one that holds pairs back when the overlap is long.
  const [identity, differences] = [used.identity ?? USUAL_IDENTITY, used.differences];
  const alone = every.find((row) => Math.abs(row.identity - identity) < 1e-9);
  const held = alone && differences !== null ? alone.merges - outcomes.merged : 0;
  const limits = differences !== null
    ? `This run had two limits at once: the reads had to agree on at least ${identity} of the overlap and to differ at no more than ${differences} bases.${held > 0 ? ` The second is the one that held pairs back: ${withThousands(held)} pairs agree on ${identity} or more of their overlap and still differ at more than ${differences} bases.` : ''}`
    : `This run had Min identity ${identity} as its only limit.`;
  return h('section', { class: 'pair-card limit' },
    h('header', {},
      h('div', {},
        h('h3', {}, 'How much the two reads may differ'),
        h('p', {}, `The curve says how many of all pairs agree on at least a share of their overlap, which is what “Min identity” alone would merge. ${limits} Move the handle to a share, on the curve or with the slider.`))),
    h('ul', { class: 'pair-key drawn in-row', 'aria-label': 'What the chart shows' },
      h('li', {}, h('span', { class: 'swatches', 'aria-hidden': 'true' }, h('i', { class: 'key curve identity' })), h('span', {}, h('b', {}, 'Curve'), ' the share of all pairs that would be merged with that share as the only limit; the area under it is filled')),
      h('li', {}, h('span', { class: 'swatches', 'aria-hidden': 'true' }, h('i', { class: 'key now' })), h('span', {}, h('b', {}, 'Dashed line'), ' what this run merged')),
      h('li', {}, h('span', { class: 'swatches', 'aria-hidden': 'true' }, h('i', { class: 'key handle identity' })), h('span', {}, h('b', {}, 'Handle'), ' the share you try; the sentence under the chart reads the curve there'))),
    h('div', { class: 'pair-chart' }, svg),
    h('div', { class: 'limit-slide', style: `padding:0 ${(100 * right) / width}% 0 ${(100 * left) / width}%` }, slider),
    h('div', { class: 'limit-choice' }, said, again ? button : null));
}

/**
 * The curve to choose "Min quality" from: how many pairs would still be
 * merged when a merged read may hold no base below a quality. `rows`
 * are as `lowestQualitiesOf` reads them; `again(options)` runs the step
 * with other values of its options.
 */
function qualityChooser(rows, outcomes, used, again) {
  const pairs = outcomes.pairs;
  const [width, height, left, right, top, base] = [1000, 230, 46, 104, 30, 180];
  const [least, most] = [rows[0].quality, rows[rows.length - 1].quality];
  const x = (quality) => left + ((width - left - right) * (quality - least)) / (most - least);
  const y = (share) => base - (base - top) * share;
  const shareOf = (row) => row.pairs / pairs;
  const state = { quality: used.quality ?? 20 };
  const rowAt = (quality) => rows.reduce((best, row) => (Math.abs(row.quality - quality) < Math.abs(best.quality - quality) ? row : best), rows[0]);

  const handle = h('g', { class: 'handle' }, h('line', { y1: top - 6, y2: base }), h('circle', { r: 6 }));
  const said = h('p', { class: 'limit-said' });
  const button = h('button', { type: 'button', class: 'primary' });
  const slider = h('input', { type: 'range', min: least, max: most, step: 1, 'aria-label': 'Min quality' });
  const set = (quality) => {
    const row = rowAt(quality);
    state.quality = row.quality;
    slider.value = String(row.quality);
    handle.setAttribute('transform', `translate(${x(row.quality).toFixed(1)} 0)`);
    handle.querySelector('circle').setAttribute('cy', y(shareOf(row)));
    const change = row.pairs - outcomes.merged;
    said.replaceChildren(...[
      h('b', {}, row.quality === 0 ? 'Without a limit' : `Min quality ${row.quality}`), row.quality === 0 ? ', ' : ` leaves out a merged read with a base that is wrong more often than ${oneIn(row.quality).replace('1 wrong base in', '1 time in')}: `,
      h('b', {}, percent(row.pairs, pairs)), ` of the pairs would be merged (${withThousands(row.pairs)})`,
      change > 0 ? `, ${withThousands(change)} more than in this run.` : change < 0 ? `, ${withThousands(-change)} fewer than in this run.` : ', as many as in this run.']);
    button.textContent = row.quality === 0 ? 'Merge again without Min quality' : `Merge again with Min quality ${row.quality}`;
  };
  slider.addEventListener('input', () => set(Number(slider.value)));
  button.addEventListener('click', () => again({ 'min-quality': state.quality === 0 ? '' : String(state.quality) }));

  const curve = rows.map((row) => point(x(row.quality), y(shareOf(row)))).join('L');
  const svg = h('svg', { class: 'limit-svg', viewBox: `0 0 ${width} ${height}`, role: 'img', 'aria-label': `Share of the pairs whose merged read has no base below a quality, for qualities from ${least} to ${most}` },
    h('defs', {}, h('linearGradient', { id: 'quality-fill', x1: 0, x2: 0, y1: 0, y2: 1 }, h('stop', { offset: '0%', class: 'stop merged strong' }), h('stop', { offset: '100%', class: 'stop merged weak' }))),
    [0, 0.25, 0.5, 0.75, 1].map((share) => h('g', {},
      h('line', { class: 'grid', x1: left, x2: width - right, y1: y(share), y2: y(share) }),
      h('text', { class: 'tick', x: left - 8, y: y(share) + 4, 'text-anchor': 'end' }, `${100 * share} %`))),
    h('path', { class: 'fill quality', d: `M${point(x(least), y(0))}L${curve}L${point(x(most), y(0))}Z` }),
    h('path', { class: 'curve merged-pairs', d: `M${curve}` }),
    h('line', { class: 'now', x1: left, x2: width - right, y1: y(outcomes.merged / pairs), y2: y(outcomes.merged / pairs) }),
    h('text', { class: 'tick meaning', x: width - right + 8, y: y(outcomes.merged / pairs) + 4 }, `this run: ${percent(outcomes.merged, pairs)}`),
    h('line', { class: 'axis', x1: left, x2: width - right, y1: base, y2: base }),
    rows.filter((row) => row.quality % 5 === 0).map((row) => h('g', {},
      h('line', { class: 'axis', x1: x(row.quality), x2: x(row.quality), y1: base, y2: base + 4 }),
      h('text', { class: 'tick', x: x(row.quality), y: base + 17, 'text-anchor': 'middle' }, String(row.quality)))),
    // What a quality stands for, along the top.
    [10, 20, 30, 40].filter((quality) => quality >= least && quality <= most).map((quality) => h('text', { class: 'tick meaning', x: x(quality), y: top - 14, 'text-anchor': 'middle' }, `wrong 1 time in ${withThousands(10 ** (quality / 10))}`)),
    h('text', { class: 'axis-title', x: left, y: height - 6 }, 'no limit'),
    h('text', { class: 'axis-title', x: width - right, y: height - 6, 'text-anchor': 'end' }, 'strict: every base of the merged read must be this sure'),
    handle);
  const pick = (event) => {
    if (event.type === 'pointermove' && event.buttons === 0) return;
    const box = svg.getBoundingClientRect();
    const across = ((event.clientX - box.left) / box.width) * width;
    set(least + ((Math.min(Math.max(across, left), width - right) - left) / (width - left - right)) * (most - least));
  };
  svg.addEventListener('pointerdown', pick);
  svg.addEventListener('pointermove', pick);
  set(state.quality);

  return h('section', { class: 'pair-card limit' },
    h('header', {},
      h('div', {},
        h('h3', {}, 'The least sure base of a merged read'),
        h('p', {}, `“Min quality” leaves out a merged read when any of its bases has a quality below the limit. It is the quality of the merged read: in the overlap, the one worked out from both reads, so a base on which the reads differ and that stays unsure counts. The curve says how many of all pairs would still be merged at each limit. ${used.quality === null ? 'This run had no such limit.' : `This run had Min quality ${used.quality}.`} Move the handle to a quality, on the curve or with the slider.`))),
    h('ul', { class: 'pair-key drawn in-row', 'aria-label': 'What the chart shows' },
      h('li', {}, h('span', { class: 'swatches', 'aria-hidden': 'true' }, h('i', { class: 'key curve quality' })), h('span', {}, h('b', {}, 'Curve'), ' the share of all pairs that would still be merged with that limit; the area under it is filled')),
      h('li', {}, h('span', { class: 'swatches', 'aria-hidden': 'true' }, h('i', { class: 'key now' })), h('span', {}, h('b', {}, 'Dashed line'), ' what this run merged')),
      h('li', {}, h('span', { class: 'swatches', 'aria-hidden': 'true' }, h('i', { class: 'key handle quality' })), h('span', {}, h('b', {}, 'Handle'), ' the limit you try; the sentence under the chart reads the curve there')),
      h('li', {}, h('span', { class: 'swatches', 'aria-hidden': 'true' }, h('i', { class: 'key words' }, '1 in 100')), h('span', {}, h('b', {}, 'Above the chart'), ' how often a base of that quality is wrong'))),
    h('div', { class: 'pair-chart' }, svg),
    h('div', { class: 'limit-slide', style: `padding:0 ${(100 * right) / width}% 0 ${(100 * left) / width}%` }, slider),
    h('div', { class: 'limit-choice' }, said, again ? button : null));
}

/**
 * The part of the summary of the merge step about the two reads.
 * `cycles` (the two reads by cycle), `typical` (the length of a merged
 * read of the middle pair), `overlaps`, `identities` and `profile` (the
 * merged reads) are as `merge.js` reads them; `used` is `{ identity, differences }` as the run was set, and
 * `again(identity)` runs the step with that share alone.
 */
export function pairDiagnosis({ cycles, typical, overlaps, identities, profile, outcomes, used, again, byDifferences = null, sampled = [], lowest = [] }) {
  if (cycles.length === 0 || !typical) return null;
  const all = differencesOf(cycles);
  return h('div', { class: 'pair-diagnosis' },
    h('h3', { class: 'part' }, 'How the two reads of a pair agree'),
    h('p', { class: 'part-lead' }, `Over the ${withThousands(overlaps?.pairs ?? outcomes.pairs)} pairs whose reads overlap: the merged ones and those left out because their reads differ too much.`),
    glance(overlaps, all, identities),
    alongTheReads(cycles, profile, typical),
    identities.length > 1 ? limitChooser(identities, outcomes, used, again) : null,
    lowest.length > 1 ? qualityChooser(lowest, outcomes, used, again) : null,
    pairExamples({ byDifferences, sampled, used, identities }));
}
