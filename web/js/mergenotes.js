// The notes on the figures of the merge step that say why pairs were not
// merged: the setting that left them out with its value in this run,
// what the pairs that were left out have, and a small plot of them
// beside the merged pairs with the limit between. The numbers come
// from the tables of `preprocess merge-pairs`.

import { h } from './dom.js';
import { agreementSplit, differencesSplit, lowestQualitySplit } from './merge.js';
import { withThousands } from './tables.js';

/** The value of a setting as a number, or null when it was not set. */
const numberIn = (settings, name) => {
  const text = settings?.get(name);
  return text === undefined || text === '' || Number.isNaN(Number(text)) ? null : Number(text);
};

/**
 * How a run was set, for the parts of the summary that speak of it:
 * `{ identity, differences, quality }`, null for a limit that was not
 * set. From the settings the run wrote; `typed` (the values of the
 * form) stands in for a run that wrote none.
 */
export function usedOf(settings, typed) {
  if (!settings) return typed;
  return { identity: numberIn(settings, 'min-identity'), differences: numberIn(settings, 'max-differences'), quality: numberIn(settings, 'min-quality') };
}

const [WIDTH, LEFT, RIGHT, TOP, ROW] = [330, 62, 12, 22, 18];

/**
 * Two groups of pairs on one measure, each as a box: from the tenth to
 * the ninetieth in a hundred as a line, the middle half as a box, the
 * median as a mark. `cut` is the limit between them, with its name.
 */
function boxes({ from, to, groups, cut, name, tick = (value) => String(value) }) {
  const shown = groups.filter((group) => group.spread);
  const x = (value) => LEFT + ((WIDTH - LEFT - RIGHT) * (Math.min(to, Math.max(from, value)) - from)) / Math.max(1, to - from);
  const base = TOP + ROW * shown.length + 4;
  return h('svg', { class: 'note-plot', viewBox: `0 0 ${WIDTH} ${base + 30}`, role: 'img', 'aria-label': `${name}: ${shown.map((group) => `${group.label} ${tick(group.spread.low)} to ${tick(group.spread.high)}, median ${tick(group.spread.median)}`).join('; ')}${cut ? `; the limit is ${tick(cut.value)}` : ''}` },
    shown.map((group, at) => {
      const y = TOP + ROW * at + ROW / 2;
      const { low, lower, median, upper, high } = group.spread;
      return h('g', { class: `group ${group.kind}` },
        h('text', { class: 'label', x: LEFT - 8, y: y + 4, 'text-anchor': 'end' }, group.label),
        h('line', { class: 'whisker', x1: x(low), x2: x(high), y1: y, y2: y }),
        h('rect', { class: 'box', x: x(lower) - 1.5, y: y - 5, width: Math.max(3, x(upper) - x(lower) + 3), height: 10, rx: 2 }),
        h('line', { class: 'median', x1: x(median), x2: x(median), y1: y - 7, y2: y + 7 }));
    }),
    h('line', { class: 'axis', x1: LEFT, x2: WIDTH - RIGHT, y1: base, y2: base }),
    [from, to].map((value) => h('text', { class: 'tick', x: x(value), y: base + 13, 'text-anchor': value === from ? 'start' : 'end' }, tick(value))),
    h('text', { class: 'tick', x: (LEFT + WIDTH - RIGHT) / 2, y: base + 26, 'text-anchor': 'middle' }, name),
    cut ? h('g', { class: 'cut' },
      h('line', { x1: x(cut.value), x2: x(cut.value), y1: TOP - 6, y2: base }),
      h('text', { class: 'tick', x: x(cut.value), y: TOP - 10, 'text-anchor': x(cut.value) > WIDTH - 90 ? 'end' : x(cut.value) < LEFT + 40 ? 'start' : 'middle' }, cut.label)) : null);
}

/** The middle of a spread and where eight in ten lie, in words: "15 bases in the middle (eight in ten: 13 to 18)". */
const spreadSaid = (spread, unit = '', of = (value) => String(value)) => (spread.low === spread.high ? `${of(spread.median)}${unit}` : `${of(spread.median)}${unit} in the middle (eight in ten: ${of(spread.low)} to ${of(spread.high)})`);

/** The ends of an axis that holds the groups and the limit, with a little room, within `[least, most]`. */
function reachOf(groups, cut, least, most) {
  const values = groups.filter((group) => group.spread).flatMap((group) => [group.spread.low, group.spread.high]).concat(cut);
  const room = Math.max(1, Math.round(0.08 * (Math.max(...values) - Math.min(...values))));
  return [Math.max(least, Math.min(...values) - room), Math.min(most, Math.max(...values) + room)];
}

/**
 * The note on the figure of a reason for not merging, as a function
 * that gives its parts when the note opens. `context` holds what the
 * summary read: `{ settings, used, pairs, lowest, identities,
 * byDifferences }`, `pairs` the pairs left out for this reason.
 */
export function reasonNote(outcome, { settings, used, pairs, lowest = [], identities = [], byDifferences = null }) {
  const set = (name, usual) => numberIn(settings, name) ?? usual;
  const many = withThousands(pairs);
  const part = (name, ...content) => h('span', { class: name }, ...content);
  const setting = (...content) => part('note-setting', h('b', {}, 'Setting. '), ...content);
  const these = (...content) => part('note-these', h('b', {}, 'These pairs. '), ...content);

  if (outcome === 'base of low quality' && used.quality !== null) {
    const split = lowest.length > 1 ? lowestQualitySplit(lowest, used.quality) : { leftOut: null, merged: null };
    return () => [
      part('note-what', 'The pair was merged, but the merged read holds a base that is not sure enough.'),
      setting(`Min quality ${used.quality}: a merged read is left out when any of its bases has a quality under ${used.quality}, which means wrong more than 1 time in ${withThousands(Math.round(10 ** (used.quality / 10)))}.`),
      split.leftOut ? these(`The least sure base of the ${many} reads left out has quality ${spreadSaid(split.leftOut)}.`, split.merged ? ` In the merged reads it has quality ${spreadSaid(split.merged)}.` : '') : null,
      split.leftOut ? boxes({ from: 0, to: lowest[lowest.length - 1].quality, name: 'lowest quality of a base in the merged read', cut: { value: used.quality, label: `Min quality ${used.quality}` },
        groups: [{ label: 'left out', kind: 'left-out', spread: split.leftOut }, { label: 'merged', kind: 'merged', spread: split.merged }] }) : null];
  }

  if (outcome === 'reads differ too much') {
    const identity = used.identity ?? 0.9;
    const byNumber = byDifferences ? differencesSplit(byDifferences) : { leftOut: null, merged: null };
    const byShare = identities.length > 1 && byDifferences ? agreementSplit(identities, byDifferences.pairs, identity) : { leftOut: null, merged: null };
    // The plot stands on the measure of the limit that leaves pairs out: the number when one is set, else the share.
    const numbered = used.differences !== null;
    const reach = byNumber.leftOut ? Math.max(used.differences ?? 0, byNumber.leftOut.high) + 2 : 0;
    const percent = (value) => (value < Math.round(100 * (identities.at(-1)?.identity ?? 0.5)) ? `under ${value + 1} %` : `${value} %`);
    return () => [
      part('note-what', 'The reads overlap, but differ at too many bases of the overlap.'),
      setting(`Min identity ${identity}: the reads must agree on at least ${Math.round(100 * identity)} % of the overlap. `, numbered ? `Max differences ${used.differences}: and differ at no more than ${used.differences} bases. A pair must keep both.` : 'Max differences is not set: the number of differing bases has no limit.'),
      byNumber.leftOut ? these(`The ${many} pairs left out differ at ${spreadSaid(byNumber.leftOut, ' bases')}`, !numbered && byShare.leftOut ? ` and agree on ${spreadSaid(byShare.leftOut, ' of their overlap', percent)}.` : '.', byNumber.merged ? ` The merged pairs differ at ${spreadSaid(byNumber.merged, ' bases')}.` : '') : null,
      numbered && byNumber.leftOut ? boxes({ from: 0, to: reach, name: 'bases of the overlap on which the reads differ', cut: { value: used.differences + 0.5, label: `Max differences ${used.differences}` },
        groups: [{ label: 'merged', kind: 'merged', spread: byNumber.merged }, { label: 'left out', kind: 'left-out', spread: byNumber.leftOut }], tick: (value) => String(Math.floor(value)) }) : null,
      !numbered && byShare.leftOut ? (() => {
        const groups = [{ label: 'left out', kind: 'left-out', spread: byShare.leftOut }, { label: 'merged', kind: 'merged', spread: byShare.merged }];
        const [from, to] = reachOf(groups, Math.round(100 * identity), Math.round(100 * identities.at(-1).identity) - 1, 100);
        return boxes({ from, to, name: 'share of the overlap on which the reads agree', cut: { value: Math.round(100 * identity), label: `Min identity ${identity}` }, groups, tick: percent });
      })() : null];
  }

  const said = {
    'no overlap found': [`The two reads share no stretch of ${Math.min(16, set('min-overlap', 16))} bases or more: the fragment is longer than the two reads reach, or the ends of the reads are too poor.`, `Min overlap ${set('min-overlap', 16)}. Nothing more can be said of these pairs: no overlap was found to measure.`],
    'overlap too short': ['The two reads overlap, by fewer bases than are asked for.', `Min overlap ${set('min-overlap', 16)}: the reads must share at least that many bases.`],
    'forward read too short': ['After its unread end was cut off, too little of the first read was left.', `Min length ${set('min-length', 64)}: a read must keep at least that many bases. The end is cut off when ${set('min-tail', 5)} or more bases of quality ${set('tail-quality', 2)} or lower stand there.`],
    'reverse read too short': ['After its unread end was cut off, too little of the second read was left.', `Min length ${set('min-length', 64)}: a read must keep at least that many bases. The end is cut off when ${set('min-tail', 5)} or more bases of quality ${set('tail-quality', 2)} or lower stand there.`],
    'read runs past the other': ['One read runs past the start of the other, which happens when the fragment is shorter than a read.', '“Discard staggered” is on: such pairs are left out. Without it they are merged and the ends that stick out are dropped.'],
    'merged read too short': ['The pair was merged, but the merged read is shorter than asked for.', `Min merged length ${settings?.get('min-merged-length') || 'as set'}.`],
    'merged read too long': ['The pair was merged, but the merged read is longer than asked for.', `Max merged length ${settings?.get('max-merged-length') || 'as set'}.`],
    'base of low quality': ['The pair was merged, but the merged read holds a base under the quality asked for with “Min quality”.', null],
  }[outcome] ?? ['Pairs that were not merged for this reason.', null];
  return () => [part('note-what', said[0]), said[1] ? setting(said[1]) : null];
}
