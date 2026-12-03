// What became of the read pairs, and how sure the merged reads are.
//
// `preprocess merge-pairs` writes three small tables beside the merged
// reads: `<output>.pairs.tsv` (what became of the pairs),
// `<output>.lengths.tsv` (the pairs that overlap, by the length of the
// merged read) and `<output>.qualities.tsv` (the qualities of the merged
// reads, base by base). Here they are read; nothing is drawn.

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
