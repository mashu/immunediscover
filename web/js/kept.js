// Analyses kept between visits.
//
// The files of an analysis and what was set and run are written to the
// browser's own storage for this page (the origin private file system):
// a folder per analysis, with the files and one description,
// `analysis.json`. Nothing leaves the computer. Reads that were added
// from the disk are not copied when they are large: they are still on
// the disk, and only the steps that read them need them again.
//
// A page that `immunediscover serve --workdir` hands out keeps them in
// a folder of the computer that serves it instead, laid out in the same
// way: every browser that opens the page finds them there, and they are
// files that can be copied from that folder. No file larger than 500 MB
// is sent there.
//
// A file is kept under its own name, below `files/` of its analysis: a
// file `split/donor-01.fastq.gz` of the page is the file
// `files/split/donor-01.fastq.gz`. A name the folder of the server does
// not take is no name of a file that is kept, in either storage
// (`isPlainName`). What the program writes into its hidden work folder
// (`.immunediscover/`) is not kept: it holds what the program finds
// again when a step needs it, and a result that is kept is there
// without it.
//
// One page keeps an analysis at a time: the description holds a
// revision, and a page writes nothing when the analysis was changed
// elsewhere since the page opened or last kept it.

import { hidden } from './files.js';
import { sizeOf } from './tables.js';

/** Files added by hand that are larger than this are not copied. */
export const LARGEST_COPIED = 200 * 1024 * 1024;

/** No file larger than this is sent to the folder of a server; the server takes none (`serve/folder.rs`). */
export const LARGEST_SERVED = 500 * 1024 * 1024;

const DESCRIPTION = 'analysis.json';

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

/** A folder of the browser's storage for this page. */
class StoredFolder {
  constructor(handle) {
    this.handle = handle;
  }

  async names() {
    const names = [];
    for await (const name of this.handle.keys()) names.push(name);
    return names;
  }

  async folder(name) {
    return new StoredFolder(await this.handle.getDirectoryHandle(name, { create: true }));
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
    const file = await this.handle.getFileHandle(name, { create: true });
    const writable = await file.createWritable();
    await writable.write(blob);
    await writable.close();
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
export class ServedFolder {
  constructor(address, ask = (...asked) => fetch(...asked)) {
    this.address = address;
    this.ask = ask;
  }

  /** The names in the folder; none in a folder that is not there. Throws when the server does not answer or refuses. */
  async names() {
    const answer = await this.asked(this.address, { cache: 'no-store' });
    if (answer.status === 404) return [];
    await refused(answer);
    return answer.json();
  }

  async folder(name) {
    return new ServedFolder(`${this.address}${encodeURIComponent(name)}/`, this.ask);
  }

  /** A file of the folder, or null when there is none of that name. Throws when it cannot be read. */
  async read(name) {
    const answer = await this.asked(`${this.address}${encodeURIComponent(name)}`, { cache: 'no-store' });
    if (answer.status === 404) return null;
    await refused(answer);
    return answer.blob();
  }

  /** The answer of the server to `asked` at `address`; an error when it does not answer. */
  async asked(address, asked) {
    try {
      return await this.ask(address, asked);
    } catch {
      throw new Error('the server of this page does not answer');
    }
  }

  /** What the server did with `asked`; an error says in its own words why it did not. */
  async done(name, asked) {
    await refused(await this.asked(`${this.address}${encodeURIComponent(name)}`, asked));
  }

  async write(name, blob) {
    await this.done(name, { method: 'PUT', body: blob });
  }

  async remove(name) {
    await this.done(name, { method: 'DELETE' });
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
export class MemoryFolder {
  constructor() {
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

/** Where the file at `path` lies below `store`: the folder it is in and its name. */
async function placeOf(store, path) {
  const parts = keptAs(path);
  if (!parts) return null;
  let folder = store;
  for (const part of parts.slice(0, -1)) folder = await folder.folder(part);
  return { folder, name: parts.at(-1) };
}

/** What the description says of a file: `{ path, from, added, size, copied, why? }`. */
const described = (file) => ({
  path: file.path, from: file.from, added: file.added, size: file.size ?? file.blob.size, copied: Boolean(file.copied),
  ...(file.copied || !file.why ? {} : { why: file.why }),
});

/** The analyses kept in a folder. `now` gives the time, in milliseconds. */
export class Kept {
  constructor(folder, now = () => Date.now()) {
    this.folder = folder;
    this.now = now;
    /** id -> path -> the `added` number of the copy that is stored */
    this.stored = new Map();
    /** id -> the files of the analysis that the page did not get when it opened it: `[{ path, from, added, size, copied, why }]` */
    this.missing = new Map();
    /** id -> the revision of the description this page read or wrote last */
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
  async list() {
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
  }

  /** The description of an analysis, or null when there is none. Throws when it cannot be read. */
  async about(id) {
    if (!isPlainName(id)) return null;
    const blob = await (await this.folder.folder(id)).read(DESCRIPTION);
    if (!blob) return null;
    try {
      return JSON.parse(await blob.text());
    } catch {
      throw new Error(`the description of the analysis ${id} is no JSON`);
    }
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
   * Nothing is written when the description in the folder is not the
   * one this page read or wrote last (`ChangedElsewhere`).
   *
   * Whatever `files` hold, the work files of the program are left out,
   * and a file that cannot be kept under its name is named and not
   * copied (`filesToKeep`).
   */
  save(id, about, given, missing = this.missing.get(id) ?? []) {
    const files = given
      .filter((file) => !isWorkFile(file.path))
      .map((file) => (file.copied && !keptAs(file.path) ? { ...file, copied: false, why: 'name' } : file));
    return this.inTurn(async () => {
      const folder = await this.folder.folder(id);
      const there = await this.about(id);
      if (there && there.revision !== this.revisions.get(id)) throw new ChangedElsewhere(false);
      if (!there && this.revisions.has(id)) throw new ChangedElsewhere(true);
      const store = await folder.folder('files');
      const stored = this.stored.get(id) ?? new Map();
      this.stored.set(id, stored);
      const wanted = new Map(files.filter((file) => file.copied).map((file) => [file.path, file]));
      const held = new Set(files.map((file) => file.path));
      const carried = missing.filter((file) => !held.has(file.path));
      for (const path of [...stored.keys()]) {
        if (wanted.has(path)) continue;
        if (!carried.some((file) => file.path === path)) {
          const place = await placeOf(store, path);
          if (place) await place.folder.remove(place.name);
        }
        stored.delete(path);
      }
      for (const [path, file] of wanted) {
        if (stored.get(path) === file.added) continue;
        const place = await placeOf(store, path);
        await place.folder.write(place.name, file.blob);
        stored.set(path, file.added);
      }
      const revision = `${this.now()}-${Math.random().toString(36).slice(2, 10)}`;
      const description = {
        ...about,
        updated: this.now(),
        revision,
        files: [...files.map(described), ...carried.map(described)],
      };
      // The description last: it only names files that are there.
      await folder.write(DESCRIPTION, new Blob([JSON.stringify(description)], { type: 'application/json' }));
      this.revisions.set(id, revision);
      this.missing.set(id, carried);
      return description;
    });
  }

  /**
   * An analysis as it was kept: `{ about, files, missing }`. `files` are
   * `[{ path, blob, from, added }]`; `missing` are the files that are
   * part of it and that the page did not get, `[{ path, from, added,
   * size, copied, why }]`, where `why` is
   *
   *   'large'   it was larger than the storage takes, and not copied
   *   'name'    the storage takes no file of its name, and it was not copied
   *   'unread'  it was copied and could not be read now (`error` says why)
   *   'gone'    it was copied and is no longer there
   */
  open(id) {
    return this.inTurn(async () => {
      const about = await this.about(id);
      if (!about) return null;
      const store = await (await this.folder.folder(id)).folder('files');
      const [files, missing, stored] = [[], [], new Map()];
      for (const file of about.files ?? []) {
        const entry = { path: file.path, from: file.from, added: file.added, size: file.size, copied: Boolean(file.copied) };
        if (!file.copied) {
          missing.push({ ...entry, why: file.why ?? 'large' });
          continue;
        }
        let blob = null;
        try {
          const place = await placeOf(store, file.path);
          blob = place ? await place.folder.read(place.name) : null;
        } catch (error) {
          missing.push({ ...entry, why: 'unread', error: error?.message || String(error) });
          continue;
        }
        if (blob) {
          files.push({ path: file.path, blob, from: file.from, added: file.added });
          stored.set(file.path, file.added);
        } else missing.push({ ...entry, why: 'gone' });
      }
      this.stored.set(id, stored);
      this.missing.set(id, missing.map(({ error, ...file }) => file));
      this.revisions.set(id, about.revision);
      return { about, files, missing };
    });
  }

  /** Forget what this page knows of an analysis it has not written: it is kept anew from the next `save`. */
  forget(id) {
    this.stored.delete(id);
    this.missing.delete(id);
    this.revisions.delete(id);
  }

  remove(id) {
    return this.inTurn(async () => {
      this.forget(id);
      await this.folder.remove(id);
    });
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
  say(was('gone'), (files) => `Kept once, and no longer in ${where}: ${listed(files)}. Add ${it(files, 'it', 'them')} again, or run the step that wrote ${it(files, 'it', 'them')}.`);
  const large = unkept.filter((file) => file.why === 'large');
  const named = unkept.filter((file) => file.why === 'name');
  say(large, (files) => `Not kept, because larger than ${limit}: ${listed(files)}. ${it(files, 'It is', 'They are')} on this page until it is closed.`);
  say(named, (files) => `Not kept, because ${where} takes no file of ${it(files, 'its name', 'their names')}: ${listed(files)}. ${it(files, 'It is', 'They are')} on this page until it is closed.`);
  return said;
}
