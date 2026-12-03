// What became of the read pairs, and how sure the merged reads are.
//
// `preprocess merge-pairs` writes two small tables beside the merged
// reads: `<output>.pairs.tsv` (what became of the pairs) and
// `<output>.lengths.tsv` (the pairs that overlap, by the length of the
// merged read). Here they are read; nothing is drawn.

const numberOf = (text) => (text === undefined || text === null || text === '' || Number.isNaN(Number(text)) ? null : Number(text));

/** The rows of a table as records of the wanted columns. */
function rowsOf(table, wanted) {
  const at = wanted.map((name) => table.columns.indexOf(name));
  return table.rows.map((row) => Object.fromEntries(wanted.map((name, i) => [name, at[i] < 0 ? undefined : row[at[i]]])));
}

/**
 * What became of the pairs: `{ pairs, merged, reasons }`, with `reasons`
 * the pairs that were not merged as `[{ outcome, pairs }]`, most first.
 */
export function outcomesOf(table) {
  const rows = rowsOf(table, ['outcome', 'pairs']).map((row) => ({ outcome: row.outcome, pairs: numberOf(row.pairs) ?? 0 }));
  const merged = rows.find((row) => row.outcome === 'merged')?.pairs ?? 0;
  const reasons = rows.filter((row) => row.outcome !== 'merged').sort((a, b) => b.pairs - a.pairs);
  return { pairs: rows.reduce((sum, row) => sum + row.pairs, 0), merged, reasons };
}

/** Widths of a class of lengths that read well on an axis. */
const WIDTHS = [1, 2, 5, 10, 20, 25, 50, 100, 200, 500];

/**
 * The pairs that overlap in classes of the length of the merged read, at
 * most `most` of them: `{ width, classes }`. A class is
 * `{ from, to, merged, notMerged, overlap, differences, expectedErrors,
 * withoutDifferences, atMostOneError }`: counts of pairs, and over the
 * merged pairs the mean overlap, the mean number of differing bases and
 * the mean expected errors of a merged read (null without a merged pair).
 */
export function classesOf(table, most = 48) {
  const rows = rowsOf(table, ['merged_length', 'merged', 'not_merged_for_differences', 'overlap_mean', 'differences_mean', 'without_differences', 'expected_errors_mean', 'expected_errors_at_most_1'])
    .map((row) => Object.fromEntries(Object.entries(row).map(([name, value]) => [name, numberOf(value)])))
    .filter((row) => row.merged_length !== null);
  if (rows.length === 0) return { width: 1, classes: [] };
  const lengths = rows.map((row) => row.merged_length);
  const [shortest, longest] = [Math.min(...lengths), Math.max(...lengths)];
  const width = WIDTHS.find((size) => Math.floor(longest / size) - Math.floor(shortest / size) < most) ?? 1000;
  const classes = new Map();
  for (const row of rows) {
    const from = Math.floor(row.merged_length / width) * width;
    if (!classes.has(from)) classes.set(from, { from, to: from + width - 1, merged: 0, notMerged: 0, overlap: 0, differences: 0, expectedErrors: 0, withoutDifferences: 0, atMostOneError: 0 });
    const held = classes.get(from);
    const merged = row.merged ?? 0;
    held.merged += merged;
    held.notMerged += row.not_merged_for_differences ?? 0;
    // The means of a length are weighed by its merged pairs.
    held.overlap += merged * (row.overlap_mean ?? 0);
    held.differences += merged * (row.differences_mean ?? 0);
    held.expectedErrors += merged * (row.expected_errors_mean ?? 0);
    held.withoutDifferences += row.without_differences ?? 0;
    held.atMostOneError += row.expected_errors_at_most_1 ?? 0;
  }
  // Every class between the shortest and the longest, also the empty ones.
  const list = [];
  for (let from = Math.floor(shortest / width) * width; from <= longest; from += width) {
    const held = classes.get(from) ?? { from, to: from + width - 1, merged: 0, notMerged: 0, overlap: 0, differences: 0, expectedErrors: 0, withoutDifferences: 0, atMostOneError: 0 };
    const mean = (sum) => (held.merged > 0 ? sum / held.merged : null);
    list.push({ ...held, overlap: mean(held.overlap), differences: mean(held.differences), expectedErrors: mean(held.expectedErrors) });
  }
  return { width, classes: list };
}

/** The mean of a value of the classes over all merged pairs. */
export function overall(classes, of) {
  const merged = classes.reduce((sum, held) => sum + held.merged, 0);
  if (merged === 0) return null;
  return classes.reduce((sum, held) => sum + held.merged * (of(held) ?? 0), 0) / merged;
}
