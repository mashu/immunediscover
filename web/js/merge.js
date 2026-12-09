// What became of the read pairs, and how sure the merged reads are.
//
// `preprocess merge-pairs` writes small tables beside the merged reads:
// `<output>.pairs.tsv` (what became of the pairs), `<output>.lengths.tsv`
// (the pairs that overlap, by the length of the merged read),
// `<output>.qualities.tsv` (the qualities of the merged reads, base by
// base), `<output>.two-reads.tsv` (the two reads along the merged read,
// and where they differ) and `<output>.identities.tsv` (the pairs by how
// much of the overlap agrees). Here they are read; nothing is drawn.

const numberOf = (text) => (text === undefined || text === null || text === '' || Number.isNaN(Number(text)) ? null : Number(text));

/** The rows of a table as records of numbers of the wanted columns. */
function numbersOf(table, wanted) {
  const at = wanted.map((name) => table.columns.indexOf(name));
  return table.rows.map((row) => Object.fromEntries(wanted.map((name, i) => [name, at[i] < 0 ? null : numberOf(row[at[i]])])));
}

/**
 * What became of the pairs: `{ pairs, merged, reasons }`, with `reasons`
 * the pairs that were not merged as `[{ outcome, pairs }]`, most first.
 */
export function outcomesOf(table) {
  const [name, count] = [table.columns.indexOf('outcome'), table.columns.indexOf('pairs')];
  const rows = table.rows.map((row) => ({ outcome: row[name], pairs: numberOf(row[count]) ?? 0 }));
  const merged = rows.find((row) => row.outcome === 'merged')?.pairs ?? 0;
  const reasons = rows.filter((row) => row.outcome !== 'merged').sort((a, b) => b.pairs - a.pairs);
  return { pairs: rows.reduce((sum, row) => sum + row.pairs, 0), merged, reasons };
}

/**
 * The merged reads as a whole, from the table by length:
 * `{ merged, atMostOneError, expectedErrors, medianLength }`.
 * `expectedErrors` is the mean over all merged reads, `atMostOneError`
 * the reads with at most one expected error.
 */
export function mergedReadsOf(table) {
  const rows = numbersOf(table, ['merged_length', 'merged', 'expected_errors_mean', 'expected_errors_at_most_1']).filter((row) => (row.merged ?? 0) > 0);
  const merged = rows.reduce((sum, row) => sum + row.merged, 0);
  if (merged === 0) return { merged: 0, atMostOneError: 0, expectedErrors: null, medianLength: null };
  let seen = 0;
  const middle = [...rows].sort((a, b) => a.merged_length - b.merged_length).find((row) => (seen += row.merged) * 2 >= merged);
  return {
    merged,
    atMostOneError: rows.reduce((sum, row) => sum + (row.expected_errors_at_most_1 ?? 0), 0),
    expectedErrors: rows.reduce((sum, row) => sum + row.merged * (row.expected_errors_mean ?? 0), 0) / merged,
    medianLength: middle.merged_length,
  };
}

/**
 * The qualities of the merged reads along the read: one entry per place,
 * `{ position, reads, readTwice, mean, p10, p25, median, p75, p90, wrong }`.
 * `reads` are the merged reads long enough to have a base there,
 * `readTwice` the share of them (0 to 1) in which the base lies in the
 * overlap, `wrong` the mean probability that the base is wrong.
 */
export function profileOf(table) {
  return numbersOf(table, ['position', 'reads', 'read_twice', 'quality_mean', 'quality_p10', 'quality_p25', 'quality_median', 'quality_p75', 'quality_p90', 'error_probability'])
    .filter((row) => row.position !== null && (row.reads ?? 0) > 0)
    .map((row) => ({
      position: row.position, reads: row.reads, readTwice: (row.read_twice ?? 0) / row.reads,
      mean: row.quality_mean, p10: row.quality_p10, p25: row.quality_p25, median: row.quality_median, p75: row.quality_p75, p90: row.quality_p90,
      wrong: row.error_probability ?? 0,
    }));
}

/**
 * Where most merged reads were read twice: the first and the last place
 * at which more than half of the reads have the base in their overlap,
 * `{ from, to }`, or null when there is no such place.
 */
export function overlapOf(profile) {
  const twice = profile.filter((place) => place.readTwice > 0.5);
  return twice.length === 0 ? null : { from: twice[0].position, to: twice[twice.length - 1].position };
}

/** The mean of a value over places, weighed by the reads that have a base there. */
export function meanOver(places, of) {
  const reads = places.reduce((sum, place) => sum + place.reads, 0);
  return reads === 0 ? null : places.reduce((sum, place) => sum + place.reads * of(place), 0) / reads;
}

/**
 * The two reads of the pairs along the merged read, over every pair
 * whose reads overlap (merged or left out for its differences): one
 * entry per place, `{ position, forward, reverse, readTwice, differing,
 * settledByForward, settledByReverse, differingForward,
 * differingReverse }`.
 *
 * `forward` and `reverse` are the bases of that read at the place:
 * `{ reads, mean, p10, p25, median, p75, p90 }`, the qualities null
 * where the read has no base. `readTwice` are the pairs in which both
 * reads have a base there, `differing` those in which the two bases
 * differ. Of these, `settledByForward` and `settledByReverse` are the
 * pairs in which one read is sure enough for the kept base to get a
 * quality of 20 or more; in the rest the kept base stays unsure.
 * `differingForward` and `differingReverse` are the mean qualities of
 * the two bases where they differ.
 */
export function twoReadsOf(table) {
  const read = (row, name) => ({
    reads: row[`${name}_reads`] ?? 0, mean: row[`${name}_quality_mean`],
    p10: row[`${name}_quality_p10`], p25: row[`${name}_quality_p25`], median: row[`${name}_quality_median`],
    p75: row[`${name}_quality_p75`], p90: row[`${name}_quality_p90`],
  });
  const of = (name) => ['reads', 'quality_mean', 'quality_p10', 'quality_p25', 'quality_median', 'quality_p75', 'quality_p90'].map((what) => `${name}_${what}`);
  return numbersOf(table, ['position', ...of('forward'), ...of('reverse'), 'read_twice', 'differing', 'differing_settled_by_forward', 'differing_settled_by_reverse', 'differing_forward_quality_mean', 'differing_reverse_quality_mean'])
    .filter((row) => row.position !== null)
    .map((row) => ({
      position: row.position, forward: read(row, 'forward'), reverse: read(row, 'reverse'),
      readTwice: row.read_twice ?? 0, differing: row.differing ?? 0,
      settledByForward: row.differing_settled_by_forward ?? 0, settledByReverse: row.differing_settled_by_reverse ?? 0,
      differingForward: row.differing_forward_quality_mean, differingReverse: row.differing_reverse_quality_mean,
    }));
}

/**
 * The bases at which the two reads differ, taken together:
 * `{ readTwice, differing, settledByForward, settledByReverse, unsure,
 * forwardQuality, reverseQuality }`: the bases both reads cover, those
 * at which they differ, how many of these each read settles and how
 * many stay unsure, and the mean quality of the forward and of the
 * reverse base at them (null when the reads differ nowhere).
 */
export function differencesOf(places) {
  const sum = (of) => places.reduce((total, place) => total + of(place), 0);
  const differing = sum((place) => place.differing);
  const mean = (of) => (differing === 0 ? null : sum((place) => place.differing * (of(place) ?? 0)) / differing);
  const [settledByForward, settledByReverse] = [sum((place) => place.settledByForward), sum((place) => place.settledByReverse)];
  return {
    readTwice: sum((place) => place.readTwice), differing, settledByForward, settledByReverse,
    unsure: differing - settledByForward - settledByReverse,
    forwardQuality: mean((place) => place.differingForward), reverseQuality: mean((place) => place.differingReverse),
  };
}

/**
 * What the share of the overlap that agrees would merge as the only
 * limit: `[{ identity, pairs, share }]`, the strictest first. `share`
 * is of all pairs.
 */
export function identitiesOf(table) {
  return numbersOf(table, ['min_identity', 'pairs', 'share'])
    .filter((row) => row.min_identity !== null)
    .map((row) => ({ identity: row.min_identity, pairs: row.pairs ?? 0, share: row.share ?? 0 }));
}

/**
 * The pairs that overlap by the length of the overlap:
 * `{ rows, pairs, median, low, high }`. `rows` are
 * `[{ overlap, merged, leftOut }]` by rising length; `median` is the
 * overlap of the middle pair, `low` and `high` the lengths between
 * which eight pairs in ten lie. Null without a pair.
 */
export function overlapsOf(table) {
  const rows = numbersOf(table, ['overlap', 'merged', 'not_merged_for_differences'])
    .filter((row) => row.overlap !== null)
    .map((row) => ({ overlap: row.overlap, merged: row.merged ?? 0, leftOut: row.not_merged_for_differences ?? 0 }))
    .sort((a, b) => a.overlap - b.overlap);
  const pairs = rows.reduce((sum, row) => sum + row.merged + row.leftOut, 0);
  if (pairs === 0) return null;
  const at = (share) => {
    let seen = 0;
    return rows.find((row) => (seen += row.merged + row.leftOut) >= share * pairs).overlap;
  };
  return { rows, pairs, median: at(0.5), low: at(0.1), high: at(0.9) };
}

/**
 * The share of what went into a step that came through, from the table
 * of outcomes the program writes beside the result: the rows of `count`
 * whose `outcome` is `kept`, of all rows. Null for a table without rows.
 */
export function shareThrough(table, kept, count) {
  const [name, number] = [table.columns.indexOf('outcome'), table.columns.indexOf(count)];
  const rows = table.rows.map((row) => ({ outcome: row[name], number: numberOf(row[number]) ?? 0 }));
  const all = rows.reduce((sum, row) => sum + row.number, 0);
  return all > 0 ? (rows.find((row) => row.outcome === kept)?.number ?? 0) / all : null;
}
