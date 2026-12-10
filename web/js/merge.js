// What became of the read pairs, and how sure the merged reads are.
//
// `preprocess merge-pairs` writes small tables beside the merged reads:
// `<output>.pairs.tsv` (what became of the pairs), `<output>.lengths.tsv`
// (the pairs that overlap, by the length of the merged read),
// `<output>.qualities.tsv` (the qualities of the merged reads, base by
// base), `<output>.two-reads.tsv` (the two reads by cycle, and where
// they differ) and `<output>.identities.tsv` (the pairs by how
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
 * The two reads of the pairs by cycle, over every pair whose reads
 * overlap (merged or left out for its differences): one entry per
 * cycle, `{ cycle, forward, reverse }`. Each read is counted from its
 * own first base, because the quality of a base depends on the cycle
 * it was read in, whatever the length of the fragment.
 *
 * `forward` and `reverse` say what that read shows at the cycle:
 * `{ reads, mean, p10, p25, median, p75, p90, readTwice, differing,
 * kept, lost, differingQuality }`. `reads` have a base of the fragment
 * there (qualities null without one); `readTwice` of them lie in the
 * overlap, and `differing` of those differ from the other read. Of the
 * differing, `kept` are bases kept as settled (so much surer than the
 * other base that they get a quality of 20 or more), `lost` those that
 * lose to a settled base of the other read: this read made the error.
 * The rest stay unsure.
 */
export function cyclesOf(table) {
  const of = (name) => ['reads', 'quality_mean', 'quality_p10', 'quality_p25', 'quality_median', 'quality_p75', 'quality_p90', 'read_twice', 'differing', 'differing_kept', 'differing_lost', 'differing_quality_mean'].map((what) => `${name}_${what}`);
  const read = (row, name) => ({
    reads: row[`${name}_reads`] ?? 0, mean: row[`${name}_quality_mean`],
    p10: row[`${name}_quality_p10`], p25: row[`${name}_quality_p25`], median: row[`${name}_quality_median`],
    p75: row[`${name}_quality_p75`], p90: row[`${name}_quality_p90`],
    readTwice: row[`${name}_read_twice`] ?? 0, differing: row[`${name}_differing`] ?? 0,
    kept: row[`${name}_differing_kept`] ?? 0, lost: row[`${name}_differing_lost`] ?? 0,
    differingQuality: row[`${name}_differing_quality_mean`],
  });
  // The column was first written as `cycle`, the sequencer's word for it.
  return numbersOf(table, ['read_position', 'cycle', ...of('forward'), ...of('reverse')])
    .map((row) => ({ cycle: row.read_position ?? row.cycle, forward: read(row, 'forward'), reverse: read(row, 'reverse') }))
    .filter((row) => row.cycle !== null);
}

/**
 * The bases at which the two reads differ, taken together:
 * `{ readTwice, differing, settledByForward, settledByReverse, unsure,
 * forwardQuality, reverseQuality }`: the bases both reads cover, those
 * at which they differ, how many of these each read settles, how many
 * stay unsure, and the mean quality of the forward base and of the
 * reverse base where they differ (null when they never do). Every such
 * base is one of the forward read, so they are counted there.
 */
export function differencesOf(cycles) {
  const sum = (of) => cycles.reduce((total, cycle) => total + of(cycle.forward), 0);
  const [differing, settledByForward, settledByReverse] = [sum((read) => read.differing), sum((read) => read.kept), sum((read) => read.lost)];
  const quality = (name) => (differing === 0 ? null : cycles.reduce((total, cycle) => total + cycle[name].differing * (cycle[name].differingQuality ?? 0), 0) / differing);
  return {
    readTwice: sum((read) => read.readTwice), differing, settledByForward, settledByReverse, unsure: differing - settledByForward - settledByReverse,
    forwardQuality: quality('forward'), reverseQuality: quality('reverse'),
  };
}

/**
 * The length of a merged read of the middle pair among those that
 * overlap, merged or not, from the table by length. Null without a pair.
 */
export function typicalLengthOf(table) {
  const rows = numbersOf(table, ['merged_length', 'merged', 'not_merged_for_differences'])
    .filter((row) => row.merged_length !== null)
    .map((row) => ({ length: row.merged_length, pairs: (row.merged ?? 0) + (row.not_merged_for_differences ?? 0) }))
    .sort((a, b) => a.length - b.length);
  const pairs = rows.reduce((sum, row) => sum + row.pairs, 0);
  if (pairs === 0) return null;
  let seen = 0;
  return rows.find((row) => (seen += row.pairs) * 2 >= pairs).length;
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

/**
 * The pairs that overlap, merged or left out for their differences, by
 * the number of bases on which their two reads differ:
 * `{ rows: [{ differences, merged, leftOut }], pairs }`, the fewest
 * differences first. `pairs` are all of them.
 */
export function pairsByDifferencesOf(table) {
  const rows = numbersOf(table, ['differences', 'merged', 'not_merged_for_differences'])
    .filter((row) => row.differences !== null)
    .map((row) => ({ differences: row.differences, merged: row.merged ?? 0, leftOut: row.not_merged_for_differences ?? 0 }))
    .sort((a, b) => a.differences - b.differences);
  return { rows, pairs: rows.reduce((sum, row) => sum + row.merged + row.leftOut, 0) };
}

/**
 * The pairs the program kept as examples, a few for every number of
 * differing bases: `[{ differences, read, outcome, because, overlap,
 * forwardStart, reverseStart, forward, reverse, merged }]`. The three
 * reads are `{ bases, qualities }` with a quality for every base; the
 * reverse read is turned around, so that all three run the same way.
 * `forwardStart` and `reverseStart` are the first base of the overlap
 * in each read, counted from 0. `because` says, for a pair that was
 * left out, which limit it misses.
 */
export function sampledPairsOf(table) {
  const at = (name) => table.columns.indexOf(name);
  const read = (row, name) => {
    const [bases, qualities] = [row[at(`${name}_bases`)] ?? '', row[at(`${name}_qualities`)] ?? ''];
    return { bases, qualities: qualities === '' ? [] : qualities.split(' ').map(Number) };
  };
  if (['differences', 'read', 'forward_bases', 'reverse_bases', 'merged_bases'].some((name) => at(name) < 0)) return [];
  return table.rows.map((row) => ({
    differences: numberOf(row[at('differences')]) ?? 0,
    read: row[at('read')],
    outcome: row[at('outcome')],
    because: at('left_out_because') < 0 ? '' : row[at('left_out_because')] ?? '',
    overlap: numberOf(row[at('overlap')]) ?? 0,
    forwardStart: (numberOf(row[at('forward_overlap_start')]) ?? 1) - 1,
    reverseStart: (numberOf(row[at('reverse_overlap_start')]) ?? 1) - 1,
    forward: read(row, 'forward'),
    reverse: read(row, 'reverse'),
    merged: read(row, 'merged'),
  }));
}

/**
 * How the three reads of a sampled pair stand in columns, one base to a
 * column: `{ columns, forwardAt, reverseAt, mergedAt, overlap: [from,
 * to], differing }`. A read begins at its `…At` column; the overlap
 * covers the columns `from` up to but not `to`. `differing` lists the
 * columns at which the two reads show different bases, each with the
 * read whose base the merged read has (`kept`: forward or reverse).
 */
export function columnsOf(pair) {
  // The reverse read begins before the forward read when it runs past its start.
  const shift = Math.max(0, pair.reverseStart - pair.forwardStart);
  const [forwardAt, mergedAt, reverseAt] = [shift, shift, shift + pair.forwardStart - pair.reverseStart];
  const from = shift + pair.forwardStart;
  const differing = [];
  for (let at = 0; at < pair.overlap; at += 1) {
    const [first, second] = [pair.forward.bases[pair.forwardStart + at], pair.reverse.bases[pair.reverseStart + at]];
    if (first !== second) differing.push({ column: from + at, kept: pair.merged.bases[pair.forwardStart + at] === first ? 'forward' : 'reverse' });
  }
  return {
    columns: Math.max(forwardAt + pair.forward.bases.length, reverseAt + pair.reverse.bases.length, mergedAt + pair.merged.bases.length),
    forwardAt, reverseAt, mergedAt, overlap: [from, from + pair.overlap], differing,
  };
}

/**
 * What a limit on the lowest quality of a base would merge, the other
 * settings as they were: `[{ quality, pairs, share }]` for every limit
 * from 0 up. `pairs` have a merged read with no base below the limit;
 * `share` is of all pairs.
 */
export function lowestQualitiesOf(table) {
  return numbersOf(table, ['min_quality', 'pairs', 'share'])
    .filter((row) => row.min_quality !== null)
    .map((row) => ({ quality: row.min_quality, pairs: row.pairs ?? 0, share: row.share ?? 0 }))
    .sort((a, b) => a.quality - b.quality);
}
