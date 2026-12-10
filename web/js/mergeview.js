// The summary of the step that merges read pairs: what became of the
// pairs, and how sure the merged reads are along the read.

import { ticks } from './charts.js';
import { h, tip } from './dom.js';
import { explained } from './explain.js';
import { cyclesOf, identitiesOf, lowestQualitiesOf, meanOver, mergedReadsOf, outcomesOf, overlapOf, overlapsOf, pairsByDifferencesOf, profileOf, sampledPairsOf, typicalLengthOf } from './merge.js';
import { pairDiagnosis } from './pairsview.js';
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

/** Fewer than this share of the pairs merged, and the step counts as failed. */
const TOO_FEW = 0.5;
/** From this share of the pairs on, those that overlap but differ too much are worth a word. */
const WORTH_MERGING = 0.05;

/** From this share of the pairs on, the step merged nearly all of them. */
const NEARLY_ALL = 0.9;
/** From this share of the pairs on, a reason for not merging is worth a look. */
const WORTH_A_LOOK = 0.1;

/** How the merged pairs stand: nearly all, a part, or fewer than half, which fails the step. */
const mergedState = (outcomes) => (outcomes.merged < TOO_FEW * outcomes.pairs ? 'bad' : outcomes.merged < NEARLY_ALL * outcomes.pairs ? 'low' : 'good');
/** How a reason for not merging stands by the pairs it takes: half of them, a tenth, or few. */
const leftOutState = (pairs, all) => (pairs >= TOO_FEW * all ? 'bad' : pairs >= WORTH_A_LOOK * all ? 'low' : 'plain');

const STATE_MARKS = { good: ['✓', 'nearly all'], low: ['!', 'worth a look'], bad: ['✕', 'too many'], plain: null };

/**
 * A figure that says what became of pairs: their number, their share of
 * all pairs as a mark, a word and a bar, coloured by `state`.
 */
function outcomeFigure(name, pairs, all, state, note, meaning) {
  const merged = name === 'Merged' ? { good: ['✓', pairs === all ? '' : 'nearly all'], low: ['!', 'not all'], bad: ['✕', 'fewer than half: the step counts as failed'] } : null;
  const mark = merged ? merged[state] : STATE_MARKS[state];
  return h('div', { class: `outcome ${state}` },
    explained(h('dt', {}, name), meaning),
    h('dd', {}, withThousands(pairs)),
    h('p', { class: 'share' }, mark ? h('i', { 'aria-hidden': 'true' }, mark[0]) : null, h('b', {}, `${percent(pairs, all)} of the pairs`), mark?.[1] ? h('span', {}, mark[1]) : null),
    h('div', { class: 'share-bar', 'aria-hidden': 'true' }, h('span', { style: `width:${Math.max(pairs > 0 ? 1 : 0, (100 * pairs) / all).toFixed(1)}%` })),
    note ? h('p', {}, note) : null);
}

/**
 * What to do when many pairs overlap but were left out for their
 * differences: what the share of the overlap would merge as the only
 * limit.
 */
function differingAdvice(outcomes, identities) {
  const differing = outcomes.reasons.find((reason) => reason.outcome === 'reads differ too much')?.pairs ?? 0;
  const few = outcomes.merged < TOO_FEW * outcomes.pairs;
  if (!few && differing < WORTH_MERGING * outcomes.pairs) return null;
  const offered = identities.filter((row) => [0.9, 0.8].some((identity) => Math.abs(row.identity - identity) < 1e-9));
  return h('div', { class: 'banner note', role: 'note' },
    h('strong', {}, differing < WORTH_MERGING * outcomes.pairs ? 'Why so few pairs were merged' : `${percent(differing, outcomes.pairs)} of the pairs overlap but were not merged`),
    differing < WORTH_MERGING * outcomes.pairs
      ? h('p', {}, `The most frequent reason: ${outcomes.reasons[0]?.outcome ?? 'none'}. ${REASONS[outcomes.reasons[0]?.outcome] ?? ''}`)
      : h('p', {}, 'Their reads differ by more than the limits allow, which is usual when the overlap is long and the poor ends of both reads lie in it.',
        offered.length === 0 ? '' : [' With the share of the overlap as the only limit, ', offered.map((row, at) => [at > 0 ? ' and ' : '', h('strong', {}, percent(row.pairs, outcomes.pairs)), ` of the pairs would be merged at ${row.identity}`]), '.'],
        ' The charts below show whether the differences are settled by one of the reads, and “How much the two reads may differ” merges again with the limit you choose.'));
}

/**
 * The summary of `preprocess merge-pairs`, from the tables it writes
 * beside the merged reads. The last three are absent in a result
 * written by an earlier version of the program; the summary is then
 * the figures and the curve of the merged reads. `used` says how the
 * run was set (`{ identity, differences }`, null for a limit that was
 * not given) and `again(identity)` runs the step with that share alone.
 */
export function mergeSummary(pairsTable, lengthsTable, qualitiesTable, twoReadsTable = null, identitiesTable = null, overlapsTable = null, { used = { identity: null, differences: null, quality: null }, again = null, byDifferences = null, sampledPairs = null, lowestQualities = null } = {}) {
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

  // The two reads by cycle; none from a result that counted them another way.
  const twoReads = twoReadsTable ? cyclesOf(twoReadsTable) : [];
  const identities = identitiesTable ? identitiesOf(identitiesTable) : [];
  const overlaps = overlapsTable ? overlapsOf(overlapsTable) : null;

  return h('div', { class: 'summary' },
    differingAdvice(outcomes, identities),
    h('dl', { class: 'figures large' },
      figure('Read pairs', withThousands(outcomes.pairs), null, 'Pairs in the two files: one first read and one second read of the same fragment.'),
      outcomeFigure('Merged', outcomes.merged, outcomes.pairs, mergedState(outcomes), reads.medianLength ? `median length ${reads.medianLength} bases` : null, 'Pairs whose two reads were joined into one read. Only these go on to the next step.'),
      outcomes.reasons.slice(0, 2).map((reason) => outcomeFigure(`Not merged: ${reason.outcome}`, reason.pairs, outcomes.pairs, leftOutState(reason.pairs, outcomes.pairs), null, REASONS[reason.outcome] ?? 'Pairs that were not merged for this reason.')),
      reads.expectedErrors === null ? null : figure('Expected errors per merged read', reads.expectedErrors.toFixed(2), `${percent(reads.atMostOneError, reads.merged)} of the merged reads have at most one`, 'The expected number of wrong bases in a merged read, from the qualities of its bases: the mean over all merged reads. A read with at most one expected error most likely holds none.')),

    pairDiagnosis({
      cycles: twoReads, typical: typicalLengthOf(lengthsTable), overlaps, identities, profile, outcomes, used, again,
      byDifferences: byDifferences ? pairsByDifferencesOf(byDifferences) : null, sampled: sampledPairs ? sampledPairsOf(sampledPairs) : [],
      lowest: lowestQualities ? lowestQualitiesOf(lowestQualities) : [],
    }),
    profile.length === 0 || twoReads.length > 0 ? null : h('figure', { class: 'chart-block' },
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
