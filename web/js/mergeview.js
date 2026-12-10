// The summary of the step that merges read pairs: what became of the
// pairs, and how sure the merged reads are along the read.

import { ticks } from './charts.js';
import { h, tip } from './dom.js';
import { explained } from './explain.js';
import { cyclesOf, identitiesOf, meanOver, mergedReadsOf, outcomesOf, overlapOf, overlapsOf, pairsByDifferencesOf, profileOf, sampledPairsOf, typicalLengthOf } from './merge.js';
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

/**
 * What became of the pairs, to be seen before anything else: the share
 * that was merged, in words whether that is enough, and one bar of all
 * pairs with the merged ones first and then every reason a pair was
 * left out for.
 */
function outcomeHeadline(outcomes) {
  const { pairs, merged, reasons } = outcomes;
  const lost = pairs - merged;
  const state = merged < TOO_FEW * pairs ? 'bad' : merged < NEARLY_ALL * pairs ? 'low' : 'good';
  const [mark, verdict, more] = {
    bad: ['✕', 'Fewer than half of the pairs were merged', 'More pairs were left out than merged, so the step counts as failed. Find the reason in the bar before going on: the pairs that were left out do not reach the next step.'],
    low: ['!', `${percent(lost, pairs)} of the pairs were not merged`, 'They do not reach the next step. The bar says why they were left out.'],
    good: ['✓', lost === 0 ? 'Every pair was merged' : 'Nearly all pairs were merged', ''],
  }[state];
  const left = reasons.filter((reason) => reason.pairs > 0);
  const part = (kind, count, title) => h('span', { class: `part ${kind}`, style: `flex:${count} 1 0`, title });
  return h('section', { class: `merge-outcome ${state}` },
    h('div', { class: 'outcome-top' },
      h('p', { class: 'outcome-share' }, h('b', {}, percent(merged, pairs)), h('span', {}, ' of the pairs merged'),
        h('small', {}, `${withThousands(merged)} of ${withThousands(pairs)} pairs`)),
      h('p', { class: 'outcome-verdict' }, h('i', { 'aria-hidden': 'true' }, mark), h('strong', {}, verdict), more ? h('span', {}, more) : null)),
    h('div', { class: 'outcome-bar', role: 'img', 'aria-label': `Of ${withThousands(pairs)} pairs, ${withThousands(merged)} were merged${left.map((reason) => `, ${withThousands(reason.pairs)} not: ${reason.outcome}`).join('')}` },
      merged > 0 ? part('merged', merged, `Merged: ${withThousands(merged)} pairs`) : null,
      left.map((reason, at) => part(`not r${Math.min(at, 3)}`, reason.pairs, `Not merged, ${reason.outcome}: ${withThousands(reason.pairs)} pairs`))),
    h('ul', { class: 'outcome-key' },
      h('li', {}, h('i', { class: 'merged', 'aria-hidden': 'true' }), explained(h('span', {}, 'Merged'), 'Pairs whose two reads were joined into one read. Only these go on to the next step.'), h('b', {}, withThousands(merged)), h('small', {}, percent(merged, pairs))),
      left.map((reason, at) => h('li', {}, h('i', { class: `not r${Math.min(at, 3)}`, 'aria-hidden': 'true' }),
        explained(h('span', {}, `Not merged: ${reason.outcome}`), REASONS[reason.outcome] ?? 'Pairs that were not merged for this reason.'), h('b', {}, withThousands(reason.pairs)), h('small', {}, percent(reason.pairs, pairs))))));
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
export function mergeSummary(pairsTable, lengthsTable, qualitiesTable, twoReadsTable = null, identitiesTable = null, overlapsTable = null, { used = { identity: null, differences: null }, again = null, byDifferences = null, sampledPairs = null } = {}) {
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
    outcomeHeadline(outcomes),
    h('dl', { class: 'figures large' },
      reads.medianLength ? figure('Length of a merged read', `${reads.medianLength}`, 'bases, the median', 'Half of the merged reads are longer than this and half are shorter.') : null,
      reads.expectedErrors === null ? null : figure('Expected errors per merged read', reads.expectedErrors.toFixed(2), `${percent(reads.atMostOneError, reads.merged)} of the merged reads have at most one`, 'The expected number of wrong bases in a merged read, from the qualities of its bases: the mean over all merged reads. A read with at most one expected error most likely holds none.')),

    pairDiagnosis({
      cycles: twoReads, typical: typicalLengthOf(lengthsTable), overlaps, identities, profile, outcomes, used, again,
      byDifferences: byDifferences ? pairsByDifferencesOf(byDifferences) : null, sampled: sampledPairs ? sampledPairsOf(sampledPairs) : [],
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
