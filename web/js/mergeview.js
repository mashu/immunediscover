// The summary of the step that merges read pairs: what became of the
// pairs, and how sure the merged reads are along their lengths.

import { along } from './charts.js';
import { h } from './dom.js';
import { explained } from './explain.js';
import { classesOf, outcomesOf, overall } from './merge.js';
import { withThousands } from './tables.js';

const percent = (part, whole) => (whole > 0 ? `${((100 * part) / whole).toFixed(part / whole >= 0.0995 ? 0 : 1)} %` : '');
const figure = (name, value, note, meaning) => h('div', {}, explained(h('dt', {}, name), meaning), h('dd', {}, value), note ? h('p', {}, note) : null);
const decimals = (digits) => (value) => value.toFixed(digits);

/** What a reason for not merging means, in a sentence. */
const REASONS = {
  'no overlap found': 'The two reads share no stretch of 16 bases or more: the fragment is longer than the two reads reach, or the ends of the reads are too poor.',
  'reads differ too much': 'The reads overlap, but differ at more bases than “Max differences” allows, or agree on a smaller share of the overlap than “Min identity” asks for.',
  'forward read too short': 'After the unread end was cut off, too little of the first read was left.',
  'reverse read too short': 'After the unread end was cut off, too little of the second read was left.',
};

/** A block with a chart, its heading and what it shows. */
const block = (title, about, chart) => h('figure', { class: 'chart-block' },
  h('figcaption', {}, h('div', {}, h('h3', {}, title)), about.map((text) => h('p', {}, text))),
  chart);

/**
 * The summary of `preprocess merge-pairs`, from the two tables it writes
 * beside the merged reads.
 */
export function mergeSummary(pairsTable, lengthsTable) {
  const outcomes = outcomesOf(pairsTable);
  if (outcomes.pairs === 0) return h('p', { class: 'empty' }, 'The files hold no read pairs.');
  const { width, classes } = classesOf(lengthsTable);
  const name = (held) => (width === 1 ? `${held.from} bases` : `${held.from} to ${held.to} bases`);
  const errors = overall(classes, (held) => held.expectedErrors);
  const overlap = overall(classes, (held) => held.overlap);
  const sureReads = classes.reduce((sum, held) => sum + held.atMostOneError, 0);
  const overlapOf = (held) => (held.overlap === null ? null : `the two reads overlap by ${held.overlap.toFixed(0)} bases (mean)`);

  return h('div', { class: 'summary' },
    h('dl', { class: 'figures large' },
      figure('Read pairs', withThousands(outcomes.pairs), null, 'Pairs in the two files: one first read and one second read of the same fragment.'),
      figure('Merged', withThousands(outcomes.merged), `${percent(outcomes.merged, outcomes.pairs)} of the pairs`, 'Pairs whose two reads were joined into one read. Only these go on to the next step.'),
      outcomes.reasons.slice(0, 2).map((reason) => figure(`Not merged: ${reason.outcome}`, withThousands(reason.pairs), `${percent(reason.pairs, outcomes.pairs)} of the pairs`, REASONS[reason.outcome] ?? 'Pairs that were not merged for this reason.')),
      errors === null ? null : figure('Expected errors per merged read', errors.toFixed(2), `${percent(sureReads, outcomes.merged)} of the merged reads have at most one`, 'The expected number of wrong bases in a merged read, from the qualities of its bases: the mean over all merged reads. A read with at most one expected error most likely holds none.')),

    classes.length === 0 ? null : [
      block('Merged reads by length',
        ['A merged read is as long as the fragment it was read from, indices included. The peak should be the length of your amplicons.',
          overlap === null ? '' : `The shorter the merged read, the more its two reads overlap: here by ${overlap.toFixed(0)} bases on average.`],
        along(classes.map((held) => ({
          label: name(held), tick: String(held.from), value: held.merged,
          lines: [overlapOf(held), held.merged > 0 ? `${percent(held.withoutDifferences, held.merged)} of them agree at every base of the overlap` : null].filter(Boolean),
        })), { unit: 'merged reads' })),

      block('How sure a merged read is, by its length',
        ['The expected number of wrong bases in a merged read of each length (mean). Lower is surer.',
          'A base in the overlap was read twice. Where the two reads agree it is surer than in either read; where they differ, the surer base is kept. As a rule a long overlap, which gives a short merged read, therefore leaves fewer expected errors. With a short overlap the poor ends of the two reads cover only each other, and the bases before them were read once.'],
        along(classes.map((held) => ({
          label: name(held), tick: String(held.from), value: held.expectedErrors,
          lines: [`${withThousands(held.merged)} merged reads`, overlapOf(held), held.merged > 0 ? `${percent(held.atMostOneError, held.merged)} of them have at most one expected error` : null].filter(Boolean),
        })), { unit: 'expected errors per read', write: decimals(2) })),

      block('How many of the pairs that overlap were merged, by length',
        ['Of the pairs whose reads overlap to give a read of this length, the share that was merged. The others were left out because their reads differ too much.',
          'The limits are the same for every length (“Max differences”, “Min identity”). Where a column is low, many pairs of that length were left out. A long overlap has more bases at which two reads can differ; a short one lies in the poor ends of both reads.'],
        along(classes.map((held) => {
          const all = held.merged + held.notMerged;
          return {
            label: name(held), tick: String(held.from), value: all > 0 ? (100 * held.merged) / all : null,
            lines: [`${withThousands(held.merged)} merged, ${withThousands(held.notMerged)} left out for their differences`, held.differences === null ? null : `the merged pairs differ at ${held.differences.toFixed(1)} bases of the overlap (mean)`].filter(Boolean),
          };
        }), { unit: '% of the pairs that overlap', write: decimals(0), highest: 100 })),
    ]);
}
