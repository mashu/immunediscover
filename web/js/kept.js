// Analyses kept between visits.
//
// The files of an analysis and what was set and run are written to the
// browser's own storage for this page (the origin private file system):
// a folder per analysis, with the files and one description,
// `analysis.json`. Nothing leaves the computer. Reads that were added
// from the disk are not copied when they are large: they are still on
// the disk, and only the steps that read them need them again.
//
// A page that `immunediscover serve --work-dir` hands out keeps them in
// a folder of the computer that serves it instead, laid out in the same
// way: every browser that opens the page finds them there, and they are
// files that can be copied from that folder. No file larger than 500 MB
// is sent there.
//
// A file is kept under its own name, below `files/` of its analysis: a
// file `split/donor-01.fastq.gz` of the page is the file
// `files/split/donor-01.fastq.gz`. A name the folder of the server does
// not take is no name of a file that is kept, in either storage
// (`isPlainName`).
//
// Files that are kept already are never written over. Once an analysis
// is kept, the files that are new or were written again go to a folder
// of their own, `files-<revision>/`, laid out as `files/` is, and the
// description says of every file which folder it is in. Writing the
// description is the one step in which the analysis becomes the new one:
// a save that is broken off before leaves it as it was. Only after it
// are the files removed that no longer belong to it.
//
// What the program writes into its hidden work folder
// (`.immunediscover/`) is not kept: it holds what the program finds
// again when a step needs it, and a result that is kept is there
// without it.
//
// One page keeps an analysis at a time: the description holds a
// revision, and a page changes nothing when the analysis was changed
// elsewhere since the page opened or last kept it. Two tabs of one
// browser take turns (Web Locks). Two browsers on one server do not see
// each other: the server writes the description only where the one that
// lies there is still the one this page read (`Folder.replace`).

import { hidden } from './files.js';
import { sizeOf } from './tables.js';

/** Files added by hand that are larger than this are not copied. */
export const LARGEST_COPIED = 200 * 1024 * 1024;

/** No file larger than this is sent to the folder of a server; the server takes none (`serve/folder.rs`). */
export const LARGEST_SERVED = 500 * 1024 * 1024;

const DESCRIPTION = 'analysis.json';

/** The folder of the files an analysis was first kept with, and of all files of one kept before the files had versions. */
const FILES = 'files';

/** The folder of the files that came with a later revision. */
const folderOf = (revision) => `${FILES}-${revision}`;

/** The time a folder of files was written at, from its name (`folderOf`), or null for any other name. */
function writtenAt(name) {
  const [, time] = /^files-(\d+)-[a-z0-9]+$/.exec(name) ?? [];
  return time ? Number(time) : null;
}

/**
 * How long a folder of files that belongs to no description is left
 * alone, in milliseconds: another browser may still be sending them.
 * After that it is what a save that was broken off left behind.
 */
const LEFT_BEHIND_AFTER = 24 * 60 * 60 * 1000;

/** The longest name of a file or folder that is kept, in bytes (`LONGEST_NAME` in `serve/folder.rs`). */
export const LONGEST_NAME = 255;

/**
 * How deep a file may lie below `files/` of its analysis: the server
 * takes eight folders below its folder (`DEEPEST` in `serve/folder.rs`),
 * and the analysis and `files` are two of them.
 */
export const DEEPEST_FILE = 6;

/**
 * The characters that change how a text is shown without being seen
 * (Unicode's "format" characters): the same list as `INVISIBLE` in
 * `serve/folder.rs`.
 */
const INVISIBLE = [
  [0x00ad, 0x00ad], [0x0600, 0x0605], [0x061c, 0x061c], [0x06dd, 0x06dd], [0x070f, 0x070f],
  [0x0890, 0x0891], [0x08e2, 0x08e2], [0x180e, 0x180e], [0x200b, 0x200f], [0x202a, 0x202e],
  [0x2060, 0x2064], [0x2066, 0x206f], [0xfeff, 0xfeff], [0xfff9, 0xfffb], [0x110bd, 0x110bd],
  [0x110cd, 0x110cd], [0x13430, 0x1343f], [0x1bca0, 0x1bca3], [0x1d173, 0x1d17a], [0xe0001, 0xe0001],
  [0xe0020, 0xe007f],
];

const unseen = (letter) => {
  const code = letter.codePointAt(0);
  return code <= 0x1f || (code >= 0x7f && code <= 0x9f) || INVISIBLE.some(([from, to]) => code >= from && code <= to);
};

/**
 * Whether `name` is a plain name, which the folder of the server takes
 * (`is_plain_name` in `serve/folder.rs`; the cases in
 * `tests/data/names` hold both to one rule): not empty and at most
 * `LONGEST_NAME` bytes, no `/` or `\`, no dot or minus first, no blank
 * at either end, and no character that is not seen.
 */
export function isPlainName(name) {
  if (typeof name !== 'string' || name === '' || new TextEncoder().encode(name).length > LONGEST_NAME) return false;
  if (/^[.-]/.test(name) || /^\p{White_Space}|\p{White_Space}$/u.test(name)) return false;
  return ![...name].some((letter) => letter === '/' || letter === '\\' || unseen(letter));
}

/** The folders and the name a file of the page is kept under, below `files/`: `null` when it cannot be kept under its name. */
export function keptAs(path) {
  const parts = path.split('/');
  return parts.length <= DEEPEST_FILE && parts.every(isPlainName) ? parts : null;
}

/** A file of the program's hidden work folder, which is not kept. */
export const isWorkFile = (path) => hidden(path);

/**
 * What analyses are kept in: `names()`, `folder(name)` below it,
 * `read(name)`, `write(name, blob)` and `remove(name)`, which each kind
 * of folder has, and the two that write a file anew only where it is
 * still the one that was seen.
 */
export class Folder {
  /** What is in a file now, to be given to `replace`: `{ text }`, or null when there is none of that name. */
  async look(name, signal) {
    const blob = await this.read(name, signal);
    return blob && { text: await blob.text() };
  }

  /**
   * Write `text` to a file in the place of what was `seen` there
   * (`look`). Resolves to whether that was done: not when something else
   * is there by now, which then stays. A folder that cannot compare and
   * write in one step looks right before it writes, and right after.
   */
  async replace(name, text, seen) {
    if ((await this.look(name))?.text !== seen?.text) return false;
    await this.write(name, new Blob([text]));
    return (await this.look(name))?.text === text;
  }
}

/** Do `work`, which takes room in the browser's storage; an error says in plain words when there is none left. */
async function whileThereIsRoom(work) {
  try {
    return await work();
  } catch (error) {
    throw error?.name === 'QuotaExceededError' ? new Error('the storage that this browser gives the page is full') : error;
  }
}

/** A folder of the browser's storage for this page. */
class StoredFolder extends Folder {
  constructor(handle) {
    super();
    this.handle = handle;
  }

  async names() {
    const names = [];
    for await (const name of this.handle.keys()) names.push(name);
    return names;
  }

  async folder(name) {
    return new StoredFolder(await whileThereIsRoom(() => this.handle.getDirectoryHandle(name, { create: true })));
  }

  /** A file of the folder, or null when there is none of that name. Throws when it cannot be read. */
  async read(name) {
    try {
      return await (await this.handle.getFileHandle(name)).getFile();
    } catch (error) {
      if (error?.name === 'NotFoundError' || error?.name === 'TypeMismatchError') return null;
      throw error;
    }
  }

  async write(name, blob) {
    await whileThereIsRoom(async () => {
      const file = await this.handle.getFileHandle(name, { create: true });
      const writable = await file.createWritable();
      await writable.write(blob);
      await writable.close();
    });
  }

  async remove(name) {
    try {
      await this.handle.removeEntry(name, { recursive: true });
    } catch (error) {
      // Not there: nothing to remove.
      if (error?.name !== 'NotFoundError') throw error;
    }
  }
}

/** What the page's note is called that names the folder of its server (`<meta name=... content="/data/plates">`). */
const NOTE = 'immunediscover-workdir';

/**
 * A folder of the computer that serves the page. `address` is where the
 * server has it and ends in `/`; `ask` asks the server, as `fetch` does.
 */
export class ServedFolder extends Folder {
  constructor(address, ask = (...asked) => fetch(...asked)) {
    super();
    this.address = address;
    this.ask = ask;
  }

  /** The names in the folder; none in a folder that is not there. Throws when the server does not answer or refuses. */
  async names() {
    const answer = await this.asked('');
    if (answer.status === 404) return [];
    await refused(answer);
    return answer.json();
  }

  async folder(name) {
    return new ServedFolder(`${this.address}${encodeURIComponent(name)}/`, this.ask);
  }

  /** A file of the folder, or null when there is none of that name. Throws when it cannot be read, or `signal` is raised. */
  async read(name, signal) {
    const answer = await this.asked(name, { signal });
    if (answer.status === 404) return null;
    await refused(answer);
    return answer.blob();
  }

  /** What is in a file now, with the `tag` the server gives it (`ETag`): null from a server of an earlier version. */
  async look(name, signal) {
    const answer = await this.asked(name, { signal });
    if (answer.status === 404) return null;
    await refused(answer);
    return { text: await answer.text(), tag: answer.headers.get('ETag') };
  }

  /** The answer of the server to `asked` of the file `name`, or of the folder itself (`''`); an error when it does not answer. */
  async asked(name, asked = {}) {
    try {
      return await this.ask(`${this.address}${encodeURIComponent(name)}`, { cache: 'no-store', ...asked });
    } catch {
      throw new Unanswered();
    }
  }

  async write(name, blob) {
    await refused(await this.asked(name, { method: 'PUT', body: blob }));
  }

  /**
   * The server compares and writes in one step, and gives the tag of
   * what it wrote. One of an earlier version gives no tags and writes
   * whatever is there: what comes of it is looked at, as in any folder.
   */
  async replace(name, text, seen) {
    if (seen && !seen.tag) return super.replace(name, text, seen);
    const answer = await this.asked(name, { method: 'PUT', body: new Blob([text]), headers: seen ? { 'If-Match': seen.tag } : { 'If-None-Match': '*' } });
    if (answer.status === 412) return false;
    await refused(answer);
    return answer.headers.get('ETag') !== null || (await this.look(name))?.text === text;
  }

  async remove(name) {
    await refused(await this.asked(name, { method: 'DELETE' }));
  }
}

/** Raised when the server gives no answer: whether it did what it was asked is not known, and it may still do it. */
export class Unanswered extends Error {
  constructor() {
    super('the server of this page does not answer');
    this.name = 'Unanswered';
  }
}

/** An error in the words of the server when its answer says that it did not do what was asked. */
async function refused(answer) {
  if (!answer.ok) throw new Error((await answer.text()).trim() || `the server of this page answered ${answer.status}`);
}

/**
 * The folder that the server of this page keeps analyses in, and how it
 * is shown: `{ folder, shown }`. Null on a page without one.
 */
export function servedFolder(page = globalThis.document) {
  const shown = page?.querySelector?.(`meta[name="${NOTE}"]`)?.content;
  return shown ? { folder: new ServedFolder('workdir/'), shown } : null;
}

const LAST = 'immunediscover.analysis';

/** Note in this browser which analysis it worked on last; none forgets it. */
export function rememberAnalysis(id, notes) {
  try {
    const store = notes ?? globalThis.localStorage;
    if (id) store.setItem(LAST, id);
    else store.removeItem(LAST);
  } catch {
    // A browser that keeps no notes opens no analysis by itself.
  }
}

/** The analysis this browser worked on last, or null. */
export function rememberedAnalysis(notes) {
  try {
    return (notes ?? globalThis.localStorage).getItem(LAST);
  } catch {
    return null;
  }
}

/** A folder in memory, for the tests and for browsers without such storage. */
export class MemoryFolder extends Folder {
  constructor() {
    super();
    this.entries = new Map();
  }

  async names() {
    return [...this.entries.keys()];
  }

  async folder(name) {
    if (!(this.entries.get(name) instanceof MemoryFolder)) this.entries.set(name, new MemoryFolder());
    return this.entries.get(name);
  }

  async read(name) {
    const entry = this.entries.get(name);
    return entry instanceof Blob ? entry : null;
  }

  async write(name, blob) {
    this.entries.set(name, blob);
  }

  async remove(name) {
    this.entries.delete(name);
  }
}

/**
 * The folder of this page in the browser's storage, or null where the
 * browser has none that a page can write to.
 */
export async function storedFolder() {
  try {
    const root = await navigator.storage.getDirectory();
    const handle = await root.getDirectoryHandle('analyses', { create: true });
    const probe = await handle.getFileHandle('.probe', { create: true });
    if (typeof probe.createWritable !== 'function') return null;
    await handle.removeEntry('.probe');
    return new StoredFolder(handle);
  } catch {
    return null;
  }
}

/** Whether a file is sent to the folder of a server: every file up to the largest the server takes. */
export const isSent = (file, largest = LARGEST_SERVED) => file.blob.size <= largest;

/**
 * A name for a new analysis that no other has. It begins with the day
 * and the time, so that the folders of analyses lie in the order they
 * were begun in: `2026-03-09-141502-k3x9qa`.
 */
export function newId(now = new Date()) {
  const two = (number) => String(number).padStart(2, '0');
  const day = `${now.getFullYear()}-${two(now.getMonth() + 1)}-${two(now.getDate())}`;
  const time = `${two(now.getHours())}${two(now.getMinutes())}${two(now.getSeconds())}`;
  return `${day}-${time}-${Math.random().toString(36).slice(2, 8).padEnd(6, '0')}`;
}

/** Whether a file of the page belongs to an analysis: not the alleles and genomes the page brings, and not a work file of the program. */
export const ofAnalysis = (file, own) => !own.includes(file.from);

/** Whether a file is copied into the storage: what the steps wrote always, what was added unless it is large. */
export function isCopied(file, addedByHand, largest = LARGEST_COPIED) {
  return !addedByHand.includes(file.from) || file.blob.size <= largest;
}

/**
 * Why a file of an analysis is not copied where it is kept, or null when
 * it is: `'name'` when its name or folders are not taken (`keptAs`),
 * `'large'` when it is larger than the storage takes. `copied(file)`
 * says whether the storage takes it by its size (`isSent`, `isCopied`).
 */
export function notCopiedBecause(file, copied) {
  if (!keptAs(file.path)) return 'name';
  return copied(file) ? null : 'large';
}

/**
 * The files of the page that make an analysis, as `save` takes them:
 * the files that do not come with the page, without the work files of
 * the program, each with whether it is copied and why not.
 */
export function filesToKeep(files, { own, copied }) {
  return files
    .filter((file) => ofAnalysis(file, own) && !isWorkFile(file.path))
    .map((file) => {
      const why = notCopiedBecause(file, copied);
      return { ...file, copied: why === null, ...(why ? { why } : {}) };
    });
}

/**
 * Raised by `save` when the analysis was changed or deleted by another
 * page since this page opened or last kept it: nothing was written.
 */
export class ChangedElsewhere extends Error {
  constructor(deleted) {
    super(deleted
      ? 'it was deleted in another tab or browser after it was opened here, and nothing was written'
      : 'it was changed in another tab or browser after it was opened here, and nothing was written, so that neither overwrites the other');
    this.name = 'ChangedElsewhere';
    this.deleted = deleted;
  }
}

/** The folder and the name of a file as its description has it (`described`), below the folder of its analysis; null when it has no name to be kept under. */
async function placeOf(analysis, { path, folder }) {
  const parts = keptAs(path);
  if (!parts) return null;
  let at = await analysis.folder(folder);
  for (const part of parts.slice(0, -1)) at = await at.folder(part);
  return { folder: at, name: parts.at(-1) };
}

/**
 * What the description says of a file: `{ path, from, added, run, size,
 * copied, folder, why? }`, with the folder of the analysis a copied file
 * is in. An analysis kept before the files had versions names none: its
 * files are in `files`.
 */
const described = (file, folder = file.folder ?? FILES) => ({
  path: file.path, from: file.from, added: file.added, size: file.size ?? file.blob.size, copied: Boolean(file.copied),
  ...(file.run === undefined ? {} : { run: file.run }),
  ...(file.copied ? { folder } : {}),
  ...(file.copied || !file.why ? {} : { why: file.why }),
});

/** The files that a description says are copied: where each is, below the folder of the analysis -> the file. */
const placesIn = (about) => new Map((about?.files ?? []).filter((file) => file.copied).map((file) => [`${file.folder ?? FILES}/${file.path}`, file]));

/** Do `work` while no other tab of this browser works on the analysis `id`, where the browser can see to it. */
function takingTurns(id, work) {
  const locks = globalThis.navigator?.locks;
  return locks ? locks.request(`immunediscover.analysis.${id}`, work) : work();
}

/** The revision of a description; one kept before there were revisions has the same as any other such. */
const revisionOf = (about) => about.revision ?? 'none';

/** The analyses kept in a folder. `now` gives the time, in milliseconds. */
export class Kept {
  constructor(folder, now = () => Date.now()) {
    this.folder = folder;
    this.now = now;
    /** id -> the files of the analysis that the page did not get when it opened it: `[{ path, from, added, size, copied, folder, why }]` */
    this.missing = new Map();
    /**
     * id -> `{ known, tried }`: the revision of the description this page
     * read or wrote last, and that of one it wrote without hearing
     * whether it arrived; each null when there is none
     */
    this.revisions = new Map();
    this.last = Promise.resolve();
  }

  /** One thing after the other: two saves never write at once. */
  inTurn(work) {
    const next = this.last.then(work, work);
    this.last = next.catch(() => {});
    return next;
  }

  /**
   * What is kept, the one worked on last first: `[{ id, name, updated,
   * steps, bytes }]`. An analysis whose description cannot be read is
   * left out; a folder that cannot be listed is an error.
   */
  list() {
    return this.inTurn(async () => {
      const found = [];
      for (const id of await this.folder.names()) {
        let about = null;
        try {
          about = await this.about(id);
        } catch {
          continue;
        }
        if (about) found.push({ id, name: about.name, created: about.created, updated: about.updated, steps: about.steps ?? [], bytes: (about.files ?? []).reduce((sum, file) => sum + (file.copied ? file.size : 0), 0) });
      }
      return found.sort((a, b) => b.updated - a.updated);
    });
  }

  /**
   * The description of an analysis: `{ seen, about }`, what lies in the
   * folder (`Folder.look`) and what it says, both null when there is
   * none. Throws when it cannot be read.
   */
  async #described(id, signal) {
    const seen = isPlainName(id) ? await (await this.folder.folder(id)).look(DESCRIPTION, signal) : null;
    try {
      return { seen, about: seen && JSON.parse(seen.text) };
    } catch {
      throw new Error(`the description of the analysis ${id} is no JSON`);
    }
  }

  /** What the description of an analysis says, or null when there is none. Throws when it cannot be read. */
  async about(id, signal) {
    return (await this.#described(id, signal)).about;
  }

  /**
   * The description of an analysis this page works on (`#described`),
   * with nulls when it is to be kept for the first time. Throws
   * `ChangedElsewhere` when the one in the folder is not one this page
   * read or wrote.
   */
  async #ours(id) {
    const there = await this.#described(id);
    const { known, tried } = this.revisions.get(id) ?? { known: null, tried: null };
    if (there.about && ![known, tried].includes(revisionOf(there.about))) throw new ChangedElsewhere(false);
    if (!there.about && known !== null) throw new ChangedElsewhere(true);
    return there;
  }

  /**
   * Keep an analysis: `about` is its description (anything that can be
   * written as JSON; `updated`, `revision` and `files` are set here),
   * `files` are `[{ path, blob, from, added, copied, why }]` as
   * `filesToKeep` gives them. Files that are stored already and have
   * not changed are left alone; files that are no longer part of the
   * analysis are removed.
   *
   * `missing` are files of the analysis that the page does not hold:
   * they stay named in the description as they were, and a file of them
   * that lies in the folder stays there. By default they are the files
   * that were missing when this page opened the analysis, less those it
   * holds now.
   *
   * Nothing of the analysis is changed when the description in the
   * folder is not the one this page read or wrote last
   * (`ChangedElsewhere`), or when writing fails: it stays as it was kept
   * before.
   *
   * Whatever `files` hold, the work files of the program are left out,
   * and a file that cannot be kept under its name is named and not
   * copied (`filesToKeep`).
   */
  save(id, about, given, missing = this.missing.get(id) ?? []) {
    const files = given
      .filter((file) => !isWorkFile(file.path))
      .map((file) => (file.copied && !keptAs(file.path) ? { ...file, copied: false, why: 'name' } : file));
    return this.inTurn(() => takingTurns(id, async () => {
      const { seen, about: before } = await this.#ours(id);
      const analysis = await this.folder.folder(id);
      const revision = `${this.now()}-${Math.random().toString(36).slice(2, 10)}`;
      const folder = before ? folderOf(revision) : FILES;
      // A file that is stored already stays where it is; the others go to the folder of this revision.
      const lost = new Set(this.missing.get(id)?.map((file) => file.path));
      const stored = new Map((before?.files ?? []).filter((file) => file.copied && !lost.has(file.path)).map((file) => [file.path, file]));
      const isStored = (file) => stored.get(file.path)?.added === file.added;
      const held = new Set(files.map((file) => file.path));
      const carried = missing.filter((file) => !held.has(file.path));
      const description = {
        ...about,
        updated: this.now(),
        revision,
        files: [...files.map((file) => described(file, isStored(file) ? stored.get(file.path).folder : folder)), ...carried.map((file) => described(file))],
      };
      try {
        for (const file of files) {
          if (!file.copied || isStored(file)) continue;
          const place = await placeOf(analysis, { path: file.path, folder });
          await place.folder.write(place.name, file.blob);
        }
        // Sending the files can take long: somebody may have kept the analysis meanwhile.
        await this.#describe(id, analysis, description, seen);
      } catch (error) {
        await this.#takeBack(id, analysis, description, folder);
        throw error;
      }
      this.missing.set(id, carried);
      await this.#removeUnused(analysis, before, description);
      return description;
    }));
  }

  /** Whether the analysis is kept as the description with this revision says. */
  async #isKeptAs(id, revision) {
    const about = await this.about(id);
    return about !== null && revisionOf(about) === revision;
  }

  /**
   * Write the description of an analysis in the place of the one that
   * was `seen` when the save began: with it, the analysis becomes the
   * new one. Where the writing ends with an error, the folder is asked
   * whether it was done: the answer of a server can be lost on its way.
   */
  async #describe(id, analysis, description, seen) {
    const { revision } = description;
    const { known } = this.revisions.get(id) ?? { known: null };
    this.revisions.set(id, { known, tried: revision });
    let isWritten;
    try {
      isWritten = await analysis.replace(DESCRIPTION, JSON.stringify(description), seen);
    } catch (error) {
      isWritten = await this.#isKeptAs(id, revision);
      if (!isWritten) {
        // What was not answered may still arrive: `tried` stays.
        if (!(error instanceof Unanswered)) this.revisions.set(id, { known, tried: null });
        throw error;
      }
    }
    this.revisions.set(id, { known: isWritten ? revision : known, tried: null });
    if (!isWritten) throw new ChangedElsewhere((await this.about(id)) === null);
  }

  /**
   * Remove the files of a save that did not become the analysis: the
   * folder they were written to, or, where nothing describes an
   * analysis, all that is there of it. They stay while it is not known
   * whether the description that names them was written.
   */
  async #takeBack(id, analysis, { revision }, folder) {
    if (this.revisions.get(id)?.tried === revision) return;
    try {
      if ((await this.about(id)) === null) await this.folder.remove(id);
      else if (folder !== FILES) await analysis.remove(folder);
    } catch {
      // They belong to no description and do no harm; a later save removes them.
    }
  }

  /** Remove what belonged to the description `before` and does not belong to `now`, and what saves that were broken off left behind. */
  async #removeUnused(analysis, before, now) {
    const used = placesIn(now);
    const folders = new Set([...used.values()].map((file) => file.folder));
    try {
      for (const name of before ? await analysis.names() : []) {
        const time = writtenAt(name);
        const isReplaced = before.files.some((file) => file.folder === name);
        if (time !== null && !folders.has(name) && (isReplaced || this.now() - time > LEFT_BEHIND_AFTER)) await analysis.remove(name);
      }
      for (const [at, file] of placesIn(before)) {
        const folder = file.folder ?? FILES;
        const isLeft = folder === FILES || folders.has(folder);
        const place = isLeft && !used.has(at) ? await placeOf(analysis, { path: file.path, folder }) : null;
        if (place) await place.folder.remove(place.name);
      }
    } catch (error) {
      // The analysis is kept. What was not removed takes space and does no harm.
      console.warn('Files that are no longer part of the analysis could not be removed:', error);
    }
  }

  /** Read an analysis (`read`) and work on it from now on (`workOn`). */
  async open(id, signal) {
    const found = await this.read(id, signal);
    if (found) this.workOn(id, found);
    return found;
  }

  /** From now on this page keeps the analysis `id` as it was `found` by `read`: what others change of it from here on is told apart (`ChangedElsewhere`). */
  workOn(id, found) {
    this.missing.set(id, found.missing.map(({ error, ...file }) => file));
    this.revisions.set(id, { known: revisionOf(found.about), tried: null });
  }

  /**
   * An analysis as it was kept: `{ about, files, missing }`. `files` are
   * `[{ path, blob, from, added }]`; `missing` are the files that are
   * part of it and that the page did not get, `[{ path, from, added,
   * size, copied, folder, why }]`, where `why` is
   *
   *   'large'   it was larger than the storage takes, and not copied
   *   'name'    the storage takes no file of its name, and it was not copied
   *   'unread'  it was copied and could not be read now (`error` says why)
   *   'gone'    it was copied and is no longer there
   *   'other'   the file that is there has another size than the one that was copied
   *
   * Null when there is none of that name. Ends with an error once
   * `signal` is raised.
   */
  read(id, signal) {
    return this.inTurn(async () => {
      for (;;) {
        const about = await this.about(id, signal);
        if (!about) return null;
        const found = { about, ...(await this.#named(id, about, signal)) };
        signal?.throwIfAborted();
        // Kept by another page while this one read it, its files may have been removed: it is read again as it is now.
        const lacks = found.missing.some((file) => file.why === 'gone' || file.why === 'other');
        if (!lacks || (await this.about(id, signal))?.revision === about.revision) return found;
      }
    });
  }

  /** The files a description names: those that are there, and those that are missing and why (`read`). */
  async #named(id, about, signal) {
    const analysis = await this.folder.folder(id);
    const [files, missing] = [[], []];
    for (const file of about.files ?? []) {
      signal?.throwIfAborted();
      const entry = described(file);
      if (!file.copied) {
        missing.push({ ...entry, why: file.why ?? 'large' });
        continue;
      }
      let blob = null;
      try {
        const place = await placeOf(analysis, entry);
        blob = place ? await place.folder.read(place.name, signal) : null;
      } catch (error) {
        missing.push({ ...entry, why: 'unread', error: error?.message || String(error) });
        continue;
      }
      if (!blob) missing.push({ ...entry, why: 'gone' });
      else if (blob.size !== file.size) missing.push({ ...entry, why: 'other' });
      else files.push({ path: file.path, blob, from: file.from, added: file.added, run: file.run });
    }
    return { files, missing };
  }

  /** Delete an analysis. */
  remove(id) {
    return this.inTurn(() => takingTurns(id, async () => {
      await this.folder.remove(id);
      // Kept once more, it is written anew.
      this.missing.delete(id);
      this.revisions.delete(id);
    }));
  }
}

/**
 * What the page says of the files of an analysis that it does not hold
 * or did not keep: one sentence for each reason. `missing` are as
 * `open` gives them; `unkept` are files on the page that were not
 * copied (`filesToKeep`). `served` when the analysis is kept in the
 * folder of a server, `addedByHand` the origins of files that somebody
 * added.
 */
export function whyNotKept({ missing = [], unkept = [], served = false, addedByHand = [] }) {
  const listed = (files) => files.map((file) => `${file.path} (${sizeOf(file.size ?? file.blob.size)})`).join(', ');
  const it = (files, one, more) => (files.length === 1 ? one : more);
  const added = (file) => addedByHand.includes(file.from);
  const where = served ? 'the folder of the server' : 'this browser';
  const limit = sizeOf(served ? LARGEST_SERVED : LARGEST_COPIED);
  const said = [];
  const say = (files, sentence) => { if (files.length > 0) said.push(sentence(files)); };
  const was = (why) => missing.filter((file) => file.why === why);
  say(was('large').filter(added), (files) => `Not kept, because larger than ${limit}: ${listed(files)}. ${it(files, 'It is', 'They are')} still on your disk; add ${it(files, 'it', 'them')} again to run a step that reads ${it(files, 'it', 'them')}.`);
  say(was('large').filter((file) => !added(file)), (files) => `Not kept, because larger than ${limit}: ${listed(files)}. Run the step that wrote ${it(files, 'it', 'them')} again to have ${it(files, 'it', 'them')} here.`);
  say(was('name'), (files) => `Not kept, because ${where} takes no file of ${it(files, 'its name', 'their names')}: ${listed(files)}. Rename ${it(files, 'it', 'them')} and add ${it(files, 'it', 'them')} again, or run the step that wrote ${it(files, 'it', 'them')} with another name.`);
  say(was('unread'), (files) => `Kept, but could not be read when the analysis was opened: ${files.map((file) => `${file.path} (${file.error ?? 'no reason given'})`).join(', ')}. ${it(files, 'It is', 'They are')} still part of the analysis; open it again to try once more.`);
  say(was('other'), (files) => `Not the ${it(files, 'file that was', 'files that were')} kept: ${listed(files)}. ${it(files, 'The file of this name has', 'The files of these names have')} another size, so ${it(files, 'it was', 'they were')} written by something else or not to the end. Add ${it(files, 'it', 'them')} again, or run the step that wrote ${it(files, 'it', 'them')}.`);
  say(was('gone'), (files) => `Kept once, and no longer in ${where}: ${listed(files)}. Add ${it(files, 'it', 'them')} again, or run the step that wrote ${it(files, 'it', 'them')}.`);
  const large = unkept.filter((file) => file.why === 'large');
  const named = unkept.filter((file) => file.why === 'name');
  say(large, (files) => `Not kept, because larger than ${limit}: ${listed(files)}. ${it(files, 'It is', 'They are')} on this page until it is closed.`);
  say(named, (files) => `Not kept, because ${where} takes no file of ${it(files, 'its name', 'their names')}: ${listed(files)}. ${it(files, 'It is', 'They are')} on this page until it is closed.`);
  return said;
}
