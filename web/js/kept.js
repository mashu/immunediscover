// Analyses kept on this computer between visits.
//
// The files of an analysis and what was set and run are written to the
// browser's own storage for this page (the origin private file system):
// a folder per analysis, with the files and one description,
// `analysis.json`. Nothing leaves the computer. Reads that were added
// from the disk are not copied when they are large: they are still on
// the disk, and only the steps that read them need them again.

/** Files added by hand that are larger than this are not copied. */
export const LARGEST_COPIED = 200 * 1024 * 1024;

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

/** A name for a new analysis that no other has. */
export const newId = () => `${Date.now().toString(36)}-${Math.random().toString(36).slice(2, 8)}`;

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
