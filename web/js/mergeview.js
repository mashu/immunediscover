// The summary of the step that merges read pairs: what became of the
// pairs, and how sure the merged reads are along the read.

import { bars, ticks } from './charts.js';
import { h, tip } from './dom.js';
import { explained } from './explain.js';
import { differencesOf, identitiesOf, meanOver, mergedReadsOf, outcomesOf, overlapOf, overlapsOf, profileOf, twoReadsOf } from './merge.js';
import { withThousands } from './tables.js';

const percent = (part, whole) => (whole > 0 ? `${((100 * part) / whole).toFixed(part / whole >= 0.0995 ? 0 : 1)} %` : '');
const figure = (name, value, note, meaning) => h('div', {}, explained(h('dt', {}, name), meaning), h('dd', {}, value), note ? h('p', {}, note) : null);

/** What a reason for not merging means, in a sentence. */
const REASONS = {
  'no overlap found': 'The two reads share no stretch of 16 bases or more: the fragment is longer than the two reads reach, or the ends of the reads are too poor.',
  'reads differ too much': 'The reads overlap, but agree on a smaller share of the overlap than “Min identity” asks for, or differ at more bases than “Max differences” allows. With both fields empty the limits are 0.9 and 5 together.',
  'forward read too short': 'After the unread end was cut off, too little of the first read was left.',
  'reverse read too short': 'After the unread end was cut off, too little of the second read was left.',
};

/** One wrong base in so many: a probability in words. */
const oneIn = (probability) => (probability <= 0 ? 'no wrong base expected' : `1 wrong base in ${withThousands(Math.max(1, Math.round(1 / probability)))} reads`);

/**
 * The quality of the merged reads along the read, as one curve: the
 * median as a line, half of the reads and eight in ten as bands. A mark
 * over the curve shows where most reads were read twice (`overlap`).
 */
function alongTheRead(profile, overlap) {
  const width = 760;
  const left = 46;
  const right = 10;
  const top = 26;
  const tall = 200;
  const base = top + tall;
  const height = base + 44;
  const last = profile[profile.length - 1].position;
  const x = (position) => left + ((width - left - right) * (position - 1)) / Math.max(1, last - 1);
  // The scale of qualities starts a little under the lowest that is drawn, at a round number.
  const highest = Math.max(10, ...profile.map((place) => place.p90)) + 2;
  const lowest = Math.max(0, 10 * Math.floor((Math.min(...profile.map((place) => place.p10)) - 1) / 10));
  const y = (quality) => base - (tall * (Math.min(Math.max(quality, lowest), highest) - lowest)) / (highest - lowest);

  const line = (of) => profile.map((place, i) => `${i === 0 ? 'M' : 'L'}${x(place.position).toFixed(1)} ${y(of(place)).toFixed(1)}`).join('');
  const band = (low, high) => `${line(high)}${[...profile].reverse().map((place) => `L${x(place.position).toFixed(1)} ${y(low(place)).toFixed(1)}`).join('')}Z`;
  const slot = (width - left - right) / Math.max(1, last - 1);
  return h('svg', { class: 'chart profile', viewBox: `0 0 ${width} ${height}`, role: 'img', 'aria-label': `Quality of the merged reads along the read, base 1 to ${last}: the median, and the range of half and of eight in ten of the reads` },
    ticks(highest).filter((value) => value <= highest && value >= lowest).map((value) => h('g', {},
      h('line', { class: 'grid', x1: left, x2: width - right, y1: y(value), y2: y(value) }),
      h('text', { class: 'tick', x: left - 8, y: y(value) + 4, 'text-anchor': 'end' }, String(value)))),
    h('line', { class: 'axis', x1: left, x2: width - right, y1: base, y2: base }),
    overlap ? h('g', {},
      h('line', { class: 'twice', x1: x(overlap.from), x2: x(overlap.to), y1: top - 10, y2: top - 10 }),
      h('text', { class: 'tick', x: (x(overlap.from) + x(overlap.to)) / 2, y: top - 15, 'text-anchor': 'middle' }, 'read twice in most pairs')) : null,
    h('path', { class: 'band', d: band((place) => place.p10, (place) => place.p90) }),
    h('path', { class: 'band inner', d: band((place) => place.p25, (place) => place.p75) }),
    h('path', { class: 'line', d: line((place) => place.median) }),
    h('text', { class: 'tick', x: left, y: base + 16, 'text-anchor': 'middle' }, '1'),
    ticks(last).filter((value) => value >= 1).map((value) => h('text', { class: 'tick', x: x(value), y: base + 16, 'text-anchor': 'middle' }, String(value))),
    h('text', { class: 'axis-title', x: (left + width - right) / 2, y: height - 6, 'text-anchor': 'middle' }, 'Position in the merged read (base)'),
    // One place of the read answers the pointer with its numbers.
    profile.map((place) => {
      const at = x(place.position);
      const group = h('g', { class: 'mark' },
        h('rect', { class: 'hit', x: at - slot / 2, y: top, width: Math.max(1, slot), height: tall }),
        h('line', { class: 'cross', x1: at, x2: at, y1: top, y2: base }));
      tip.on(group, () => [
        h('strong', {}, `Base ${place.position}`),
        h('span', {}, `quality ${place.median} (median)`),
        h('span', {}, `half of the reads: ${place.p25} to ${place.p75}; eight in ten: ${place.p10} to ${place.p90}`),
        h('span', {}, oneIn(place.wrong)),
        h('span', {}, `read twice in ${percent(place.readTwice, 1)} of the reads`),
        h('span', {}, `${withThousands(place.reads)} merged reads are this long or longer`),
      ]);
      return group;
    }));
}

const WIDTH = 760;
const LEFT = 46;
const RIGHT = 10;

/** Where a place of the merged read lies across a chart, for reads up to `last` bases. */
const across = (last) => (position) => LEFT + ((WIDTH - LEFT - RIGHT) * (position - 1)) / Math.max(1, last - 1);

/** The marks under a chart along the merged read: the places, and what the axis is. */
const placesAxis = (x, last, base, height) => [
  h('text', { class: 'tick', x: LEFT, y: base + 16, 'text-anchor': 'middle' }, '1'),
  ticks(last).filter((value) => value >= 1).map((value) => h('text', { class: 'tick', x: x(value), y: base + 16, 'text-anchor': 'middle' }, String(value))),
  h('text', { class: 'axis-title', x: (LEFT + WIDTH - RIGHT) / 2, y: height - 6, 'text-anchor': 'middle' }, 'Position in the merged read (base)'),
];

/** One place of a chart that answers the pointer with `note`: lines of text, or nothing. */
function pointed(x, slot, top, base, place, note) {
  if (!note) return null;
  const at = x(place.position);
  const group = h('g', { class: 'mark' },
    h('rect', { class: 'hit', x: at - slot / 2, y: top, width: Math.max(1, slot), height: base - top }),
    h('line', { class: 'cross', x1: at, x2: at, y1: top, y2: base }));
  tip.on(group, () => [h('strong', {}, `Base ${place.position}`), ...note.map((line) => h('span', {}, line))]);
  return group;
}

const quality = (value) => (value === null || value === undefined ? '' : value.toFixed(value >= 9.95 || Number.isInteger(value) ? 0 : 1));

/**
 * The quality of each of the two reads along the merged read: one strip
 * for the forward read and one for the reverse read under it, on the
 * same places. In each the line is the median and the bands hold half
 * and eight in ten of the reads, as in the chart of the merged reads.
 */
function qualityOfTwoReads(places) {
  const top = 22;
  const tall = 104;
  const gap = 26;
  const last = places[places.length - 1].position;
  const x = across(last);
  const highest = 42;
  const strips = [
    { name: 'forward', label: 'Forward read (R1)', of: (place) => place.forward, top },
    { name: 'reverse', label: 'Reverse read (R2), turned around', of: (place) => place.reverse, top: top + tall + gap },
  ];
  const base = strips[1].top + tall;
  const height = base + 44;
  const slot = (WIDTH - LEFT - RIGHT) / Math.max(1, last - 1);
  // Where most pairs have a base of both reads.
  const most = Math.max(...places.map((place) => place.readTwice));
  const twice = places.filter((place) => place.readTwice > most / 2);
  return h('svg', { class: 'chart profile two-reads', viewBox: `0 0 ${WIDTH} ${height}`, role: 'img', 'aria-label': `Quality of the forward read and of the reverse read along the merged read, base 1 to ${last}: the median, and the range of half and of eight in ten of the reads` },
    twice.length === 0 ? null : h('rect', { class: 'both', x: x(twice[0].position), y: top - 4, width: Math.max(1, x(twice[twice.length - 1].position) - x(twice[0].position)), height: base - top + 4 }),
    strips.map((strip) => {
      const y = (value) => strip.top + tall - (tall * Math.min(Math.max(value, 0), highest)) / highest;
      const drawn = places.filter((place) => strip.of(place).reads > 0);
      if (drawn.length === 0) return null;
      const line = (of) => drawn.map((place, i) => `${i === 0 ? 'M' : 'L'}${x(place.position).toFixed(1)} ${y(of(strip.of(place))).toFixed(1)}`).join('');
      const band = (low, high) => `${line(high)}${[...drawn].reverse().map((place) => `L${x(place.position).toFixed(1)} ${y(low(strip.of(place))).toFixed(1)}`).join('')}Z`;
      return h('g', { class: strip.name },
        [0, 20, 40].map((value) => h('g', {},
          h('line', { class: 'grid', x1: LEFT, x2: WIDTH - RIGHT, y1: y(value), y2: y(value) }),
          h('text', { class: 'tick', x: LEFT - 8, y: y(value) + 4, 'text-anchor': 'end' }, String(value)))),
        h('text', { class: 'strip-name', x: LEFT, y: strip.top - 8 }, strip.label),
        h('path', { class: 'band', d: band((read) => read.p10, (read) => read.p90) }),
        h('path', { class: 'band inner', d: band((read) => read.p25, (read) => read.p75) }),
        h('path', { class: 'line', d: line((read) => read.median) }));
    }),
    h('line', { class: 'axis', x1: LEFT, x2: WIDTH - RIGHT, y1: base, y2: base }),
    placesAxis(x, last, base, height),
    places.map((place) => pointed(x, slot, top, base, place, [
      ...strips.map((strip) => {
        const read = strip.of(place);
        const name = strip.name === 'forward' ? 'R1' : 'R2';
        return read.reads > 0 ? `${name}: quality ${read.median} (median); half of the reads ${read.p25} to ${read.p75}; eight in ten ${read.p10} to ${read.p90}` : `${name}: no base here`;
      }),
      `both reads in ${withThousands(place.readTwice)} pairs`,
    ])));
}

/**
 * Where the two reads differ, along the merged read: of the pairs that
 * have a base of both reads at a place, the share whose two bases
 * differ, as three layers: settled by the forward read, settled by the
 * reverse read, and unsure. `enough` pairs must be read twice at a
 * place for it to be drawn.
 */
function differencesAlong(places, enough) {
  const top = 14;
  const tall = 170;
  const base = top + tall;
  const height = base + 44;
  const last = places[places.length - 1].position;
  const x = across(last);
  const drawn = places.filter((place) => place.readTwice >= enough);
  const shareOf = (count, place) => (100 * count) / place.readTwice;
  const most = Math.max(...drawn.map((place) => shareOf(place.differing, place)));
  const axis = ticks(most);
  const reach = Math.max(most, axis[axis.length - 1]);
  const y = (share) => base - (tall * share) / reach;
  // The layers from the bottom: each lies on those before it.
  const layers = [
    { name: 'forward', of: (place) => place.settledByForward },
    { name: 'reverse', of: (place) => place.settledByReverse },
    { name: 'unsure', of: (place) => place.differing - place.settledByForward - place.settledByReverse },
  ];
  const under = (at) => (place) => layers.slice(0, at).reduce((sum, layer) => sum + layer.of(place), 0);
  // Runs of places next to each other: a layer is not drawn across a place that is left out.
  const runs = [];
  for (const place of drawn) {
    const run = runs[runs.length - 1];
    if (run && run[run.length - 1].position === place.position - 1) run.push(place);
    else runs.push([place]);
  }
  const area = (run, low, high) => {
    const edge = (of, list) => list.map((place) => `${x(place.position).toFixed(1)} ${y(shareOf(of(place), place)).toFixed(1)}`).join('L');
    return `M${edge(high, run)}L${edge(low, [...run].reverse())}Z`;
  };
  const slot = (WIDTH - LEFT - RIGHT) / Math.max(1, last - 1);
  return h('svg', { class: 'chart profile differences', viewBox: `0 0 ${WIDTH} ${height}`, role: 'img', 'aria-label': `Share of the pairs whose two reads differ at a base, along the merged read, up to ${most.toFixed(1)} %: settled by the forward read, settled by the reverse read, and unsure` },
    axis.map((value) => h('g', {},
      h('line', { class: 'grid', x1: LEFT, x2: WIDTH - RIGHT, y1: y(value), y2: y(value) }),
      h('text', { class: 'tick', x: LEFT - 8, y: y(value) + 4, 'text-anchor': 'end' }, `${value} %`))),
    layers.map((layer, at) => runs.filter((run) => run.length > 1).map((run) => h('path', {
      class: `layer ${layer.name}`,
      d: area(run, under(at), (place) => under(at)(place) + layer.of(place)),
    }))),
    h('line', { class: 'axis', x1: LEFT, x2: WIDTH - RIGHT, y1: base, y2: base }),
    placesAxis(x, last, base, height),
    places.map((place) => pointed(x, slot, top, base, place, place.readTwice === 0 ? null : [
      `${withThousands(place.differing)} of ${withThousands(place.readTwice)} pairs differ here (${percent(place.differing, place.readTwice)})`,
      ...(place.differing === 0 ? [] : [
        `settled by R1: ${withThousands(place.settledByForward)}`,
        `settled by R2: ${withThousands(place.settledByReverse)}`,
        `unsure: ${withThousands(place.differing - place.settledByForward - place.settledByReverse)}`,
        `mean quality of the two bases: R1 ${quality(place.differingForward)}, R2 ${quality(place.differingReverse)}`,
      ]),
    ])));
}

/**
 * The pairs by the length of their overlap, as columns: merged, and on
 * top of them the pairs left out for their differences. Lengths are
 * gathered into classes so that at most some sixty columns are drawn.
 */
function overlapLengths(overlaps) {
  const top = 12;
  const tall = 150;
  const base = top + tall;
  const height = base + 44;
  const [first, last] = [overlaps.rows[0].overlap, overlaps.rows[overlaps.rows.length - 1].overlap];
  const wide = [1, 2, 5, 10, 20, 25, 50].find((step) => (last - first + 1) / step <= 60) ?? 100;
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
  const x = (bases) => LEFT + ((WIDTH - LEFT - RIGHT) * (bases - low)) / Math.max(1, high - low);
  const most = Math.max(...list.map((of) => of.merged + of.leftOut));
  const axis = ticks(most);
  const y = (pairs) => base - (tall * pairs) / Math.max(most, axis[axis.length - 1]);
  const thick = Math.max(1.5, x(low + wide) - x(low) - 2);
  const named = (of) => (wide === 1 ? `${of.from} bases` : `${of.from} to ${of.from + wide - 1} bases`);
  return h('svg', { class: 'chart overlaps', viewBox: `0 0 ${WIDTH} ${height}`, role: 'img', 'aria-label': `Pairs by the length of their overlap, ${first} to ${last} bases; the median is ${overlaps.median}` },
    axis.map((value) => h('g', {},
      h('line', { class: 'grid', x1: LEFT, x2: WIDTH - RIGHT, y1: y(value), y2: y(value) }),
      h('text', { class: 'tick', x: LEFT - 8, y: y(value) + 4, 'text-anchor': 'end' }, withThousands(value)))),
    list.map((of) => {
      const at = x(of.from) + 1;
      // A gap of the surface between the two parts of a column.
      const split = of.merged > 0 && of.leftOut > 0 ? 1.5 : 0;
      const group = h('g', { class: 'mark' },
        h('rect', { class: 'hit', x: x(of.from), y: top, width: x(of.from + wide) - x(of.from), height: tall }),
        of.merged > 0 ? h('rect', { class: 'bar merged', x: at, width: thick, y: y(of.merged), height: Math.max(1, base - y(of.merged)) }) : null,
        of.leftOut > 0 ? h('rect', { class: 'bar left-out', x: at, width: thick, y: y(of.merged + of.leftOut), height: Math.max(1, y(of.merged) - y(of.merged + of.leftOut) - split) }) : null);
      tip.on(group, () => [
        h('strong', {}, `Overlap of ${named(of)}`),
        h('span', {}, `${withThousands(of.merged)} pairs merged`),
        of.leftOut > 0 ? h('span', {}, `${withThousands(of.leftOut)} left out: their reads differ too much`) : null,
      ]);
      return group;
    }),
    h('line', { class: 'axis', x1: LEFT, x2: WIDTH - RIGHT, y1: base, y2: base }),
    // Round lengths between the shortest and the longest overlap.
    ticks(high - low).map((value) => value + low - (low % (ticks(high - low)[1] ?? 1))).filter((value) => value >= low && value <= high)
      .map((value) => h('text', { class: 'tick', x: x(value), y: base + 16, 'text-anchor': 'middle' }, String(value))),
    h('text', { class: 'axis-title', x: (LEFT + WIDTH - RIGHT) / 2, y: height - 6, 'text-anchor': 'middle' }, 'Length of the overlap (bases)'));
}

const key = (name, label) => h('li', {}, h('i', { class: `key ${name}`, 'aria-hidden': 'true' }), label);

/**
 * How the two reads of the pairs lie on each other and where they
 * differ: the length of the overlap, the quality of each read, the
 * differences and whether they are settled, and what the share of the
 * overlap would merge as the only limit.
 */
function twoReadsBlocks(places, overlaps, identities, pairs) {
  if (places.length === 0) return null;
  const all = differencesOf(places);
  const most = Math.max(...places.map((place) => place.readTwice));
  // A share of a handful of pairs jumps about: a place is drawn from this many on.
  const enough = Math.max(10, Math.ceil(most / 50));
  const settled = all.settledByForward + all.settledByReverse;
  const limits = identities.filter((row) => [1, 0.95, 0.9, 0.85, 0.8, 0.75, 0.7, 0.6, 0.5].includes(row.identity));
  return [
    h('h3', { class: 'part' }, 'How the two reads of a pair agree'),
    h('p', { class: 'part-lead' }, `These charts are about the two reads before they are merged, over the ${withThousands(overlaps?.pairs ?? most)} pairs whose reads overlap: the merged ones and those left out because their reads differ too much.`),
    overlaps === null ? null : h('figure', { class: 'chart-block' },
      h('figcaption', {},
        h('div', {}, h('h3', {}, 'Length of the overlap')),
        h('p', {}, `Half of the pairs overlap by ${overlaps.median} bases or more; eight in ten by ${overlaps.low} to ${overlaps.high}. The overlap is the two read lengths less the length of the fragment, so it tells how well the library fits the run: a short overlap leaves little to compare, and a long one puts the poor ends of both reads inside it, where they are compared with the good start of the other read.`),
        h('ul', { class: 'chart-legend' }, key('bar merged', 'merged'), overlaps.rows.some((row) => row.leftOut > 0) ? key('bar left-out', 'left out: the reads differ too much') : null)),
      overlapLengths(overlaps)),
    h('figure', { class: 'chart-block' },
      h('figcaption', {},
        h('div', {}, h('h3', {}, 'Quality of each read')),
        h('p', {}, 'The quality of the bases of each read, at their place in the merged read. The reverse read is turned around, so its first and best bases stand at the right and its last ones at the left. In each strip the line is the median, the dark band holds half of the reads and the light band eight in ten. The shaded part is where most pairs have a base of both reads: there a poor end of one read lies on a better part of the other.'),
        h('ul', { class: 'chart-legend' }, key('line forward', 'forward read (R1)'), key('line reverse', 'reverse read (R2)'), key('both', 'both reads'))),
      qualityOfTwoReads(places)),
    all.readTwice === 0 ? null : h('figure', { class: 'chart-block' },
      h('figcaption', {},
        h('div', {}, h('h3', {}, 'Where the two reads differ, and whether that is settled')),
        all.differing === 0
          ? h('p', {}, 'The two reads show the same base wherever both have one.')
          : [
              h('p', {}, `The two reads show different bases at ${percent(all.differing, all.readTwice)} of the bases that both cover. At such a base the one of higher quality is kept. `,
                h('strong', {}, `${percent(settled, all.differing)} of the differences are settled`),
                `: one read is so much surer than the other that the kept base is wrong in fewer than 1 case in 100 (${percent(all.settledByForward, all.differing)} by the forward read, ${percent(all.settledByReverse, all.differing)} by the reverse read). `,
                h('strong', {}, `${percent(all.unsure, all.differing)} stay unsure`),
                ': both bases are poor, or both are sure of different things. These go into the merged read with a low quality, which the expected errors of the read count.'),
              h('p', {}, 'The chart shows this place by place: how many of the pairs differ at a base, and how those differences are settled. Differences at the left of the overlap fall on the last bases of the reverse read, those at the right on the last bases of the forward read.'),
              h('ul', { class: 'chart-legend' }, key('layer forward', 'settled by the forward read (R1)'), key('layer reverse', 'settled by the reverse read (R2)'), key('layer unsure', 'unsure')),
            ]),
      all.differing === 0 || places.filter((place) => place.readTwice >= enough).length < 2 ? null : differencesAlong(places, enough)),
    limits.length === 0 ? null : h('figure', { class: 'chart-block' },
      h('figcaption', {},
        h('div', {}, h('h3', {}, 'How much of the overlap agrees')),
        h('p', {}, 'For a share of the overlap, how many of all pairs agree on at least that much. It is what “Min identity” alone would merge with that value, when “Max differences” is left empty.')),
      bars(limits.map((row) => ({
        label: `${row.identity === 1 ? '1.0' : row.identity} or more`,
        title: `Min identity ${row.identity}: ${percent(row.pairs, pairs)} of all pairs`,
        segments: [{ series: 'known', value: row.pairs, label: 'pairs' }],
      })), { unit: 'pairs', highest: pairs })),
  ];
}

/** Fewer than this share of the pairs merged, and the step counts as failed. */
const TOO_FEW = 0.5;
/** From this share of the pairs on, those that overlap but differ too much are worth a word. */
const WORTH_MERGING = 0.05;

/**
 * What to do when many pairs overlap but were left out for their
 * differences: what the share of the overlap would merge as the only
 * limit.
 */
function differingAdvice(outcomes, identities) {
  const differing = outcomes.reasons.find((reason) => reason.outcome === 'reads differ too much')?.pairs ?? 0;
  const few = outcomes.merged < TOO_FEW * outcomes.pairs;
  if (!few && differing < WORTH_MERGING * outcomes.pairs) return null;
  const offered = identities.filter((row) => [0.9, 0.8, 0.7].includes(row.identity));
  return h('div', { class: 'banner note', role: 'note' },
    h('strong', {}, differing < WORTH_MERGING * outcomes.pairs ? 'Why so few pairs were merged' : `${percent(differing, outcomes.pairs)} of the pairs overlap but were not merged`),
    differing < WORTH_MERGING * outcomes.pairs
      ? h('p', {}, `The most frequent reason: ${outcomes.reasons[0]?.outcome ?? 'none'}. ${REASONS[outcomes.reasons[0]?.outcome] ?? ''}`)
      : [
          h('p', {}, `${withThousands(differing)} pairs (${percent(differing, outcomes.pairs)}) overlap, but their reads differ by more than the limits allow. With long overlaps the poor ends of both reads lie in the overlap, and such pairs are many.`),
          offered.length === 0 ? null : h('p', {}, 'With the share of the overlap that agrees as the only limit, this much of all pairs would be merged: ',
            offered.map((row, at) => [at > 0 ? ', ' : '', h('strong', {}, percent(row.pairs, outcomes.pairs)), ` with Min identity ${row.identity}`]), '.'),
          h('p', {}, 'Enter one of these under “Min identity”, leave “Max differences” empty, and run the step again. Where two reads differ, the base of higher quality is kept; the charts under “How the two reads of a pair agree” show how often that settles it.'),
        ]);
}

/**
 * The summary of `preprocess merge-pairs`, from the tables it writes
 * beside the merged reads. The last three are absent in a result
 * written by an earlier version of the program.
 */
export function mergeSummary(pairsTable, lengthsTable, qualitiesTable, twoReadsTable = null, identitiesTable = null, overlapsTable = null) {
  const outcomes = outcomesOf(pairsTable);
  if (outcomes.pairs === 0) return h('p', { class: 'empty' }, 'The files hold no read pairs.');
  const reads = mergedReadsOf(lengthsTable);
  const profile = profileOf(qualitiesTable);
  const overlap = overlapOf(profile);
  // How sure a base is where most reads were read twice, and elsewhere.
  const inside = overlap ? profile.filter((place) => place.position >= overlap.from && place.position <= overlap.to) : [];
  const outside = overlap ? profile.filter((place) => place.position < overlap.from || place.position > overlap.to) : profile;
  const wrongIn = meanOver(inside, (place) => place.wrong);
  const wrongOut = meanOver(outside, (place) => place.wrong);

  const twoReads = twoReadsTable ? twoReadsOf(twoReadsTable) : [];
  const identities = identitiesTable ? identitiesOf(identitiesTable) : [];
  const overlaps = overlapsTable ? overlapsOf(overlapsTable) : null;

  return h('div', { class: 'summary' },
    differingAdvice(outcomes, identities),
    h('dl', { class: 'figures large' },
      figure('Read pairs', withThousands(outcomes.pairs), null, 'Pairs in the two files: one first read and one second read of the same fragment.'),
      figure('Merged', withThousands(outcomes.merged), `${percent(outcomes.merged, outcomes.pairs)} of the pairs${reads.medianLength ? `; median length ${reads.medianLength} bases` : ''}`, 'Pairs whose two reads were joined into one read. Only these go on to the next step.'),
      outcomes.reasons.slice(0, 2).map((reason) => figure(`Not merged: ${reason.outcome}`, withThousands(reason.pairs), `${percent(reason.pairs, outcomes.pairs)} of the pairs`, REASONS[reason.outcome] ?? 'Pairs that were not merged for this reason.')),
      reads.expectedErrors === null ? null : figure('Expected errors per merged read', reads.expectedErrors.toFixed(2), `${percent(reads.atMostOneError, reads.merged)} of the merged reads have at most one`, 'The expected number of wrong bases in a merged read, from the qualities of its bases: the mean over all merged reads. A read with at most one expected error most likely holds none.')),

    twoReadsBlocks(twoReads, overlaps, identities, outcomes.pairs),
    profile.length === 0 || twoReads.length === 0 ? null : h('h3', { class: 'part' }, 'The merged reads'),
    profile.length === 0 ? null : h('figure', { class: 'chart-block' },
      h('figcaption', {},
        h('div', {}, h('h3', {}, 'Quality of the merged reads, base by base')),
        h('p', {}, 'Along the merged read, from its first base to the last base of the longest one. The line is the median quality of that base over the merged reads; the dark band holds half of the reads and the light band eight in ten. A higher quality is a surer base: 30 stands for 1 wrong base in 1,000, 40 for 1 in 10,000.'),
        h('p', {}, 'In the overlap a base was read twice. Where the two reads agree, the base is surer than in either read and its quality goes up; where they differ, the surer base is kept and its quality goes down.',
          overlap && wrongIn > 0 && wrongOut > 0
            ? ` Here most pairs were read twice from base ${overlap.from} to base ${overlap.to}. Counting the few bases at which the reads differ, about 1 base in ${withThousands(Math.round(1 / wrongIn))} is expected to be wrong there; outside, 1 in ${withThousands(Math.round(1 / wrongOut))}.`
            : '',
          ' Point at the curve for the numbers of a base.'),
        h('ul', { class: 'chart-legend' },
          h('li', {}, h('i', { class: 'key line', 'aria-hidden': 'true' }), 'median'),
          h('li', {}, h('i', { class: 'key band inner', 'aria-hidden': 'true' }), 'half of the reads'),
          h('li', {}, h('i', { class: 'key band', 'aria-hidden': 'true' }), 'eight in ten reads'))),
      alongTheRead(profile, overlap)));
}
