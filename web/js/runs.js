// What a run of the program leaves among the files of the page, and
// which of those files is which.
//
// The program says what it did: the worker reports every file a run
// wrote and every file it removed (worker.js). The page takes that list
// and guesses no name from another. A table a step writes beside its
// result is looked for among the files the step wrote, by the ending
// that says what the table holds.

import { normalized } from './paths.js';

/** The log of every run. */
export const LOG_FILE = 'immunediscover.log';

/**
 * What a finished run changes among the files of the page:
 * `{ written: [{ path, blob }], removed: [path] }`. `result` is what the
 * engine reports of the run: its exit `code` (`null` when the program
 * crashed or was stopped), the `files` it wrote and the paths it
 * `removed`.
 *
 * A run that succeeded leaves all of it. A run that failed leaves its
 * lines in the log and nothing else: what it had written by then is
 * unfinished, and what the page held before stays as it was.
 */
export function changesOf(result) {
  if (result.code === 0) return { written: result.files, removed: result.removed ?? [] };
  return { written: result.files.filter((file) => file.path === LOG_FILE), removed: [] };
}

/**
 * The file a table or a set of sequences named `name` was written as:
 * the program packs what it writes with gzip unless the name says
 * otherwise, and adds `.gz` to the name then. `has(path)` says whether a
 * file is one the program wrote there: a file that was added may have
 * the plain name. `null` when neither is. `name` is as it was typed: the
 * blanks around it are not given to the program (`commandLine`), and
 * `./alleles.tsv` is `alleles.tsv`.
 */
export function writtenAs(name, has) {
  const plain = normalized(String(name ?? '').trim());
  if (plain === '') return null;
  return [plain, `${plain}.gz`].find((path) => has(path)) ?? null;
}

/**
 * The files a step shows as written by its last run, after a run that
 * succeeded: `{ computed, produced }`.
 *
 *   wrote   the files the run wrote that the page lists, in their order
 *   result  the file its result was written as, or `null` when the
 *           command has no result the page knows by name
 *   own     every file the step has written that the page lists, in the
 *           order in which they came, `[{ path, run }]`: `run` tells
 *           those of one run from those of another
 *
 * A run whose result was there already computes nothing and does not
 * write it again (`computed` is false). What the step wrote is then what
 * the run left that computed this result, and nothing of its runs under
 * other names.
 */
export function producedBy({ wrote, result, own }) {
  const computed = result === null ? wrote.length > 0 : wrote.includes(result);
  if (computed) return { computed, produced: wrote };
  const wroteIt = own.find(({ path }) => path === result) ?? own.at(-1);
  return { computed, produced: own.filter(({ run }) => run === wroteIt.run).map(({ path }) => path) };
}

/** The file of a step that is shown first: its result, or the first file it wrote. */
export function shownFirst(produced, result) {
  return (result !== null && produced.includes(result) ? result : produced[0]) ?? null;
}

/**
 * The endings of the tables that steps write beside their results. A
 * table may be packed: `.gz` after the ending is the same table.
 */
export const BESIDE = {
  /** `preprocess demultiplex`: the reads of every well that was given reads. */
  wells: '.wells.tsv',
  /** `preprocess demultiplex`: what became of the reads. */
  outcomes: '.reads.tsv',
  /** `preprocess demultiplex`: what it found out about an array index. */
  arrayIndices: '.array-indices.tsv',
  /** `preprocess merge-pairs`: what became of the pairs, and what the summary of the step is drawn from. */
  pairs: '.pairs.tsv',
  lengths: '.lengths.tsv',
  qualities: '.qualities.tsv',
  twoReads: '.two-reads.tsv',
  identities: '.identities.tsv',
  overlaps: '.overlaps.tsv',
  differences: '.differences.tsv',
  sampledPairs: '.sampled-pairs.tsv',
  lowestQualities: '.lowest-qualities.tsv',
  settings: '.settings.tsv',
  /** `discover alleles --absorb-errors`: the reads counted with a sequence. */
  absorbed: '.absorbed.tsv',
  /** `discover dgenes`: the model the run learned. */
  model: '.model.tsv',
};

/**
 * The table a step wrote beside its result: the file among `produced`
 * (the files its run wrote) whose name has the `ending`, other than the
 * `result` itself. `null` when the step wrote none.
 */
export function writtenBeside(produced, ending, result = null) {
  return produced.find((path) => path !== result && (path.endsWith(ending) || path.endsWith(`${ending}.gz`))) ?? null;
}

/**
 * What the program said went wrong, from the text it wrote: the line
 * that begins with `error` and the lines after it, without what only
 * helps in a terminal. `null` when it wrote no such line.
 */
export function errorSaid(text) {
  const lines = text.split('\n');
  const at = lines.findIndex((line) => /^error\b/i.test(line));
  if (at < 0) return null;
  return lines.slice(at).filter((line) => !/^For more information, try /.test(line)).join('\n').replace(/^error:\s*/i, '').trim();
}
