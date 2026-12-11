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

/** Files added by hand that are larger than this are not copied. */
export const LARGEST_COPIED = 200 * 1024 * 1024;

/** No file larger than this is sent to the folder of a server; the server takes none (`serve/folder.rs`). */
export const LARGEST_SERVED = 500 * 1024 * 1024;

const DESCRIPTION = 'analysis.json';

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

  async read(name) {
    try {
      return await (await this.handle.getFileHandle(name)).getFile();
    } catch {
      return null;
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
    } catch {
      // Not there: nothing to remove.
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

  async names() {
    try {
      const answer = await this.ask(this.address, { cache: 'no-store' });
      return answer.ok ? await answer.json() : [];
    } catch {
      return [];
    }
  }

  async folder(name) {
    return new ServedFolder(`${this.address}${encodeURIComponent(name)}/`, this.ask);
  }

  async read(name) {
    try {
      const answer = await this.ask(`${this.address}${encodeURIComponent(name)}`, { cache: 'no-store' });
      return answer.ok ? await answer.blob() : null;
    } catch {
      return null;
    }
  }

  /** What the server did with `asked`; an error says in its own words why it did not. */
  async done(name, asked) {
    let answer = null;
    try {
      answer = await this.ask(`${this.address}${encodeURIComponent(name)}`, asked);
    } catch {
      throw new Error('the server of this page does not answer');
    }
    if (!answer.ok) throw new Error((await answer.text()).trim() || `the server of this page answered ${answer.status}`);
  }

  async write(name, blob) {
    await this.done(name, { method: 'PUT', body: blob });
  }

  async remove(name) {
    await this.done(name, { method: 'DELETE' });
  }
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

/** Whether a file of the page belongs to an analysis: not the alleles and genomes the page brings. */
export const ofAnalysis = (file, own) => !own.includes(file.from);

/** Whether a file is copied into the storage: what the steps wrote always, what was added unless it is large. */
export function isCopied(file, addedByHand, largest = LARGEST_COPIED) {
  return !addedByHand.includes(file.from) || file.blob.size <= largest;
}

/** The analyses kept in a folder. `now` gives the time, in milliseconds. */
export class Kept {
  constructor(folder, now = () => Date.now()) {
    this.folder = folder;
    this.now = now;
    /** id -> path -> the `added` number of the copy that is stored */
    this.stored = new Map();
    this.last = Promise.resolve();
  }

  /** One thing after the other: two saves never write at once. */
  inTurn(work) {
    const next = this.last.then(work, work);
    this.last = next.catch(() => {});
    return next;
  }

  /** What is kept, the one worked on last first: `[{ id, name, updated, steps, bytes }]`. */
  async list() {
    const found = [];
    for (const id of await this.folder.names()) {
      const about = await this.about(id);
      if (about) found.push({ id, name: about.name, updated: about.updated, steps: about.steps ?? [], bytes: (about.files ?? []).reduce((sum, file) => sum + (file.copied ? file.size : 0), 0) });
    }
    return found.sort((a, b) => b.updated - a.updated);
  }

  async about(id) {
    try {
      const blob = await (await this.folder.folder(id)).read(DESCRIPTION);
      return blob ? JSON.parse(await blob.text()) : null;
    } catch {
      return null;
    }
  }

  /**
   * Keep an analysis: `about` is its description (anything that can be
   * written as JSON; `updated` and `files` are set here), `files` are
   * `[{ path, blob, from, added, copied }]`. Files that are stored
   * already and have not changed are left alone; files that are no
   * longer part of the analysis are removed.
   */
  save(id, about, files) {
    return this.inTurn(async () => {
      const folder = await this.folder.folder(id);
      const store = await folder.folder('files');
      const stored = this.stored.get(id) ?? new Map();
      this.stored.set(id, stored);
      const wanted = new Map(files.filter((file) => file.copied).map((file) => [file.path, file]));
      for (const path of [...stored.keys()]) {
        if (wanted.has(path)) continue;
        await store.remove(encodeURIComponent(path));
        stored.delete(path);
      }
      for (const [path, file] of wanted) {
        if (stored.get(path) === file.added) continue;
        await store.write(encodeURIComponent(path), file.blob);
        stored.set(path, file.added);
      }
      const described = {
        ...about,
        updated: this.now(),
        files: files.map((file) => ({ path: file.path, from: file.from, added: file.added, size: file.blob.size, copied: Boolean(file.copied) })),
      };
      // The description last: it only names files that are there.
      await folder.write(DESCRIPTION, new Blob([JSON.stringify(described)], { type: 'application/json' }));
      return described;
    });
  }

  /**
   * An analysis as it was kept: `{ about, files, missing }`. `files` are
   * `[{ path, blob, from, added }]`; `missing` are the files that were
   * part of it and were not copied, `[{ path, from, size }]`.
   */
  open(id) {
    return this.inTurn(async () => {
      const about = await this.about(id);
      if (!about) return null;
      const store = await (await this.folder.folder(id)).folder('files');
      const [files, missing, stored] = [[], [], new Map()];
      for (const file of about.files ?? []) {
        const blob = file.copied ? await store.read(encodeURIComponent(file.path)) : null;
        if (blob) {
          files.push({ path: file.path, blob, from: file.from, added: file.added });
          stored.set(file.path, file.added);
        } else missing.push({ path: file.path, from: file.from, size: file.size });
      }
      this.stored.set(id, stored);
      return { about, files, missing };
    });
  }

  remove(id) {
    return this.inTurn(async () => {
      this.stored.delete(id);
      await this.folder.remove(id);
    });
  }
}
