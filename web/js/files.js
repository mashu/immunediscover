// The files the page works with: those the user added and those the
// steps made. All are blobs; one the user added stays on the disk.

import { LOG_FILE } from './runs.js';

/** Where a file comes from that the page brought itself. */
export const FROM_DATABASE = 'database';
/**
 * Where a genome comes from that the page offers without holding it: a
 * file on a server, of which a step fetches the stretches it needs.
 */
export const FROM_GENOMES = 'genome';
/** Where the files come from that are the page's own: they come with it and belong to no analysis. */
export const OWN_OF_PAGE = [FROM_DATABASE, FROM_GENOMES];
/** Where files come from that somebody added. */
export const ADDED_BY_HAND = ['you', 'example'];
/** Whether a file was written by a run: all others were added or came with the page. */
const isWritten = ({ from }) => ![...OWN_OF_PAGE, ...ADDED_BY_HAND].includes(from);

/** A name with `what` behind it, before its ending: `alleles.tsv.gz` and `added` give `alleles-added.tsv.gz`. */
const besideName = (name, what) => name.replace(/^(.*?)((?:\.[A-Za-z0-9]+)?(?:\.gz)?)$/, `$1-${what}$2`);

export class Files extends EventTarget {
  constructor() {
    super();
    /** path -> { blob, from, added, run } ; `from` is one of the names above, a step id or "log", `run` the same for all files that one run wrote */
    this.all = new Map();
    this.count = 0;
  }

  /** Take in files that come with the page: nobody added them, and nothing is told of a change. */
  bring(files) {
    for (const { path, blob, from } of files) this.all.set(path, { blob, from, added: ++this.count });
  }

  /** Take in what a run of `from` wrote; its lines in the log are of no step. */
  write(files, from) {
    const run = this.count + 1;
    for (const { path, blob } of files) this.all.set(path, { blob, from: path === LOG_FILE ? 'log' : from, added: ++this.count, run });
  }

  /** Whether a file is there and `from` wrote or brought it. */
  isFrom(path, from) {
    return this.all.get(path)?.from === from;
  }

  /**
   * Add a file by hand; returns the name it has here. It takes the place
   * of one of that name that was added before, and never that of a file
   * the program wrote: the page would show it as the result of a step,
   * and the next steps would read it. It is `alleles-added.tsv.gz` then.
   */
  add(file, from) {
    let path = file.name;
    for (let at = 1; this.has(path) && isWritten(this.all.get(path)); at++) path = besideName(file.name, at === 1 ? 'added' : `added-${at}`);
    this.all.set(path, { blob: file, from, added: ++this.count });
    return path;
  }

  remove(path) {
    if (this.all.delete(path)) this.changed();
  }

  has(path) {
    return this.all.has(path);
  }

  blob(path) {
    return this.all.get(path)?.blob;
  }

  /** The files people see: not the intermediate ones of the program. */
  visible() {
    return [...this.all].filter(([path]) => !hidden(path)).map(([path, file]) => ({ path, ...file }));
  }

  /** Everything, as the program gets it. */
  blobs() {
    return new Map([...this.all].map(([path, file]) => [path, file.blob]));
  }

  changed() {
    this.dispatchEvent(new Event('change'));
  }
}

/**
 * The files in the groups the page lists them in: what was added, what
 * the alleles the page brought, what the preparation of the reads made,
 * what the other steps and commands made, and the log.
 *
 * `files` are `[{ path, blob, from, added }]`; `commandOf(from)` gives
 * the command behind a step or run ("search exact") and `nameOf(from)`
 * what to call it. Returns the groups that hold files:
 * `[{ id, title, parts: [{ from, title, files }] }]`, a part per step,
 * in the order in which the steps first wrote.
 */
export function groupFiles(files, { commandOf, nameOf }) {
  const groups = [
    { id: 'added', title: 'Input files', parts: [] },
    { id: 'database', title: 'Known alleles of the page', parts: [] },
    { id: 'genomes', title: 'Genomes at UCSC', parts: [] },
    { id: 'prepared', title: 'Reads prepared', parts: [] },
    { id: 'results', title: 'Results', parts: [] },
    { id: 'log', title: 'Log', parts: [] },
  ];
  const groupOf = (from) => {
    if (from === 'you' || from === 'example') return groups[0];
    if (from === 'database') return groups[1];
    if (from === 'genome') return groups[2];
    if (from === 'log') return groups[5];
    return /^preprocess\b/.test(commandOf(from) ?? '') ? groups[3] : groups[4];
  };
  for (const file of [...files].sort((a, b) => a.added - b.added)) {
    const group = groupOf(file.from);
    // What was added is one list; results are listed step by step.
    const key = ['added', 'database', 'genomes', 'log'].includes(group.id) ? group.id : file.from;
    let part = group.parts.find((entry) => entry.from === key);
    if (!part) {
      part = { from: key, title: key === group.id ? null : nameOf(file.from), files: [] };
      group.parts.push(part);
    }
    part.files.push(file);
  }
  return groups.filter((group) => group.parts.length > 0);
}

/**
 * Of `groups` (as `groupFiles` gives them), what has all the words of
 * `query` in its name, whatever their case: the groups and their parts
 * that hold such a file, with these files alone. Without a word, the
 * groups as they are.
 */
export function findFiles(groups, query) {
  const words = query.toLowerCase().split(/\s+/).filter(Boolean);
  if (words.length === 0) return groups;
  const fits = (file) => words.every((word) => file.path.toLowerCase().includes(word));
  return groups
    .map((group) => ({ ...group, parts: group.parts.map((part) => ({ ...part, files: part.files.filter(fits) })).filter((part) => part.files.length > 0) }))
    .filter((group) => group.parts.length > 0);
}

/** The files of the page are many from this number on: a field to find one by its name is worth its place. */
export const MANY_FILES = 8;

/**
 * Whether a group of files, or the files of one step within a group, is
 * unfolded. `folds` holds what was folded and unfolded by hand, by
 * `foldKey`. Left alone, the files that were added are shown, every
 * other group is folded, and within an open group the files of a step
 * are shown when it is the only step there.
 */
export function isUnfolded(folds, group, part = null) {
  const chosen = folds.get(foldKey(group, part));
  if (chosen !== undefined) return chosen;
  return part ? group.parts.length === 1 : group.id === 'added';
}

/** What a group, or a part of it, is called in the notes of what is folded. */
export const foldKey = (group, part = null) => (part ? `${group.id}/${part.from}` : group.id);

/** Intermediate files of the program live in folders that start with a dot. */
export const hidden = (path) => path.split('/').some((part) => part.startsWith('.'));

/** What kind of file a name suggests. */
export function kindOf(path) {
  const name = path.toLowerCase().replace(/\.gz$/, '');
  if (/\.(fastq|fq)$/.test(name)) return 'reads';
  if (/\.(fasta|fa|fna)$/.test(name)) return 'sequences';
  if (/\.(tsv|txt|csv)$/.test(name)) return 'table';
  if (/\.log$/.test(name)) return 'log';
  if (/\.json$/.test(name)) return 'settings';
  return 'file';
}

/** Offer a blob as a download under a name. */
export function download(name, blob) {
  const link = document.createElement('a');
  link.href = URL.createObjectURL(blob);
  link.download = name.split('/').pop();
  document.body.append(link);
  link.click();
  link.remove();
  setTimeout(() => URL.revokeObjectURL(link.href), 10000);
}
