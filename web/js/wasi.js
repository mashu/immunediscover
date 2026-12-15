// The system the program sees when it runs in a browser tab.
//
// immunediscover is compiled for WASI (preview 1): it asks its host for
// files, the clock, its arguments and somewhere to write messages. This
// module is that host. Files live in a `FileSystem` held in memory; a file
// the user picked is read straight from the disk, piece by piece, when the
// program asks for it, and is never copied anywhere else.
//
// The same module runs under node, where the tests use it.

const E = {
  SUCCESS: 0, ACCES: 2, BADF: 8, EXIST: 20, INVAL: 28, IO: 29, ISDIR: 31,
  NOENT: 44, NOSYS: 52, NOTDIR: 54, NOTEMPTY: 55, ROFS: 69, SPIPE: 70,
};
const FILETYPE = { CHARACTER_DEVICE: 2, DIRECTORY: 3, REGULAR_FILE: 4 };
const O = { CREAT: 1, DIRECTORY: 2, EXCL: 4, TRUNC: 8 };
const FDFLAG_APPEND = 1;
// Rights of a terminal: everything but seeking, which is how the program
// tells a terminal from a file.
const RIGHTS_ALL = (1n << 30n) - 1n;
const RIGHTS_TTY = RIGHTS_ALL & ~(1n << 2n) & ~(1n << 5n);

/** How the program ended when it called `exit`. */
export class Exit extends Error {
  constructor(code) {
    super(`exit ${code}`);
    this.code = code;
  }
}

/** A file kept in memory; grows as it is written. */
export class MemoryFile {
  constructor(bytes = new Uint8Array(0)) {
    this.buffer = bytes;
    this.size = bytes.length;
    this.modified = Date.now();
  }

  readInto(target, position) {
    const count = Math.max(0, Math.min(target.length, this.size - position));
    if (count > 0) target.set(this.buffer.subarray(position, position + count));
    return count;
  }

  write(source, position) {
    const end = position + source.length;
    if (end > this.buffer.length) {
      const grown = new Uint8Array(Math.max(end, this.buffer.length * 2, 65536));
      grown.set(this.buffer.subarray(0, this.size));
      this.buffer = grown;
    }
    // A hole left by seeking past the end reads as zeros.
    if (position > this.size) this.buffer.fill(0, this.size, position);
    this.buffer.set(source, position);
    this.size = Math.max(this.size, end);
    this.modified = Date.now();
    this.changed = true;
  }

  truncate(size) {
    if (size > this.buffer.length) {
      const grown = new Uint8Array(size);
      grown.set(this.buffer.subarray(0, this.size));
      this.buffer = grown;
    } else if (size > this.size) {
      this.buffer.fill(0, this.size, size);
    }
    this.size = size;
    this.modified = Date.now();
    this.changed = true;
  }

  /** The content, without the spare room kept for growing. */
  bytes() {
    return this.buffer.subarray(0, this.size);
  }
}

/**
 * A file read from a `Blob` (a file the user picked, or a result of an
 * earlier step), a window at a time. Only works where reading may block:
 * in a worker, with `FileReaderSync`.
 */
export class BlobFile {
  constructor(blob, modified = Date.now()) {
    this.blob = blob;
    this.size = blob.size;
    this.modified = modified;
    this.readOnly = true;
    this.window = null;
    this.windowStart = 0;
  }

  readInto(target, position) {
    const count = Math.max(0, Math.min(target.length, this.size - position));
    let done = 0;
    while (done < count) {
      const at = position + done;
      if (!this.window || at < this.windowStart || at >= this.windowStart + this.window.length) {
        const length = Math.max(BlobFile.WINDOW, Math.min(count - done, 64 * BlobFile.WINDOW));
        const piece = this.blob.slice(at, Math.min(this.size, at + length));
        this.window = new Uint8Array(new FileReaderSync().readAsArrayBuffer(piece));
        this.windowStart = at;
      }
      const offset = at - this.windowStart;
      const take = Math.min(count - done, this.window.length - offset);
      target.set(this.window.subarray(offset, offset + take), done);
      done += take;
    }
    return count;
  }
}
BlobFile.WINDOW = 4 * 1024 * 1024;

/**
 * A file on a server, read range by range and never fetched whole: a
 * genome of which a step needs a few stretches. Only works where a
 * request may block: in a worker. The server has to send ranges and to
 * allow the page to ask (UCSC does both for its genome files).
 */
export class RemoteFile {
  constructor(url, modified = Date.now()) {
    this.url = url;
    this.modified = modified;
    this.readOnly = true;
    this.window = null;
    this.windowStart = 0;
    this.known = null;
    /** Requests made and bytes fetched so far. */
    this.requests = 0;
    this.fetched = 0;
  }

  ask(method, range = null) {
    const request = new XMLHttpRequest();
    request.open(method, this.url, false);
    if (method === 'GET') request.responseType = 'arraybuffer';
    if (range) request.setRequestHeader('Range', `bytes=${range[0]}-${range[1]}`);
    try {
      request.send();
    } catch (error) {
      throw new Error(`${this.url} could not be reached (${error.message}). Reading a genome from its server needs a connection`);
    }
    this.requests += 1;
    return request;
  }

  /** The size of the file, asked for once. */
  get size() {
    if (this.known === null) {
      const answer = this.ask('HEAD');
      const length = Number(answer.getResponseHeader('Content-Length'));
      if (answer.status !== 200 || !Number.isFinite(length) || length <= 0) throw new Error(`${this.url}: the server does not say how large the file is (status ${answer.status})`);
      this.known = length;
    }
    return this.known;
  }

  readInto(target, position) {
    const count = Math.max(0, Math.min(target.length, this.size - position));
    let done = 0;
    while (done < count) {
      const at = position + done;
      if (!this.window || at < this.windowStart || at >= this.windowStart + this.window.length) {
        const length = Math.max(RemoteFile.WINDOW, count - done);
        const last = Math.min(this.size, at + length) - 1;
        const answer = this.ask('GET', [at, last]);
        // 200 would be the whole file: the server did not send a range.
        if (answer.status !== 206) throw new Error(`${this.url}: the server did not send the stretch that was asked for (status ${answer.status})`);
        this.window = new Uint8Array(answer.response);
        this.windowStart = at;
        this.fetched += this.window.length;
      }
      const offset = at - this.windowStart;
      const take = Math.min(count - done, this.window.length - offset);
      target.set(this.window.subarray(offset, offset + take), done);
      done += take;
    }
    return count;
  }
}
RemoteFile.WINDOW = 64 * 1024;

/** Split a path into its parts, without `.`, `..` and empty parts. */
export function normalized(path) {
  const parts = [];
  for (const part of path.split('/')) {
    if (part === '' || part === '.') continue;
    if (part === '..') parts.pop();
    else parts.push(part);
  }
  return parts.join('/');
}

/** Files and folders by path; the root is the empty path. */
export class FileSystem {
  constructor() {
    this.files = new Map();
    this.folders = new Set(['']);
    /** The paths of the files that were put here before the run. */
    this.given = new Set();
  }

  /** Give the run a file at `path`, making the folders that lead to it. */
  put(path, file) {
    const placed = this.place(path, file);
    this.given.add(normalized(path));
    return placed;
  }

  /** Place a file the run makes at `path`, making the folders that lead to it. */
  place(path, file) {
    const key = normalized(path);
    const parts = key.split('/');
    for (let i = 1; i < parts.length; i++) this.folders.add(parts.slice(0, i).join('/'));
    this.files.set(key, file);
    return file;
  }

  parentExists(key) {
    const cut = key.lastIndexOf('/');
    return this.folders.has(cut < 0 ? '' : key.slice(0, cut));
  }

  /** Names directly inside a folder, with whether each is a folder. */
  entries(folder) {
    const prefix = folder === '' ? '' : folder + '/';
    const found = [];
    const direct = (key) => key.startsWith(prefix) && key !== folder && !key.slice(prefix.length).includes('/');
    for (const key of this.folders) if (key !== '' && direct(key)) found.push({ name: key.slice(prefix.length), folder: true });
    for (const key of this.files.keys()) if (direct(key)) found.push({ name: key.slice(prefix.length), folder: false });
    return found.sort((a, b) => (a.name < b.name ? -1 : a.name > b.name ? 1 : 0));
  }
}

const encoder = new TextEncoder();
const decoder = new TextDecoder();

/**
 * One run of the program.
 *
 *   const wasi = new Wasi({ args, env, fs, stdout, stderr });
 *   const instance = await WebAssembly.instantiate(module, wasi.imports(module));
 *   const code = wasi.start(instance);
 *
 * `stdout` and `stderr` are called with the bytes the program writes.
 */
export class Wasi {
  constructor({ args = [], env = {}, fs = new FileSystem(), stdout = () => {}, stderr = () => {}, terminal = true, memory = null, spawn = null }) {
    this.args = args.map((arg) => encoder.encode(arg + '\0'));
    this.env = Object.entries(env).map(([name, value]) => encoder.encode(`${name}=${value}\0`));
    this.fs = fs;
    this.out = { 1: stdout, 2: stderr };
    this.terminal = terminal;
    // 0-2: the standard streams; 3: the root folder, which the program is
    // told about before it starts.
    this.fds = new Map([
      [0, { kind: 'stream' }], [1, { kind: 'stream' }], [2, { kind: 'stream' }],
      [3, { kind: 'folder', path: '' }],
    ]);
    this.nextFd = 4;
    // A program built for threads brings no memory of its own: all its
    // threads work in one that the host hands to each of them. `spawn`
    // starts a thread and answers with its number.
    this.memory = memory;
    this.spawn = spawn;
  }

  view() {
    return new DataView(this.memory.buffer);
  }

  bytes(pointer, length) {
    return new Uint8Array(this.memory.buffer, pointer, length);
  }

  /** The path a call names, relative to the folder `fd` stands for. */
  path(fd, pointer, length) {
    const folder = this.fds.get(fd);
    if (!folder || folder.kind !== 'folder') return null;
    // Copied first: text cannot be read straight out of shared memory.
    const given = decoder.decode(this.bytes(pointer, length).slice());
    return normalized(folder.path + '/' + given);
  }

  writeList(list, pointersAt, bufferAt) {
    const view = this.view();
    let at = bufferAt;
    list.forEach((item, i) => {
      view.setUint32(pointersAt + 4 * i, at, true);
      this.bytes(at, item.length).set(item);
      at += item.length;
    });
    return E.SUCCESS;
  }

  writeSizes(list, countAt, sizeAt) {
    const view = this.view();
    view.setUint32(countAt, list.length, true);
    view.setUint32(sizeAt, list.reduce((sum, item) => sum + item.length, 0), true);
    return E.SUCCESS;
  }

  writeFilestat(at, filetype, size, modified) {
    const view = this.view();
    const time = BigInt(Math.round(modified ?? 0)) * 1000000n;
    view.setBigUint64(at, 0n, true);
    view.setBigUint64(at + 8, 0n, true);
    view.setUint8(at + 16, filetype);
    view.setBigUint64(at + 24, 1n, true);
    view.setBigUint64(at + 32, BigInt(size), true);
    view.setBigUint64(at + 40, time, true);
    view.setBigUint64(at + 48, time, true);
    view.setBigUint64(at + 56, time, true);
    return E.SUCCESS;
  }

  /** Go through the buffers a read or write call lists. */
  eachBuffer(iovs, count, action) {
    const view = this.view();
    let total = 0;
    for (let i = 0; i < count; i++) {
      const pointer = view.getUint32(iovs + 8 * i, true);
      const length = view.getUint32(iovs + 8 * i + 4, true);
      if (length === 0) continue;
      const done = action(this.bytes(pointer, length));
      total += done;
      if (done < length) break;
    }
    return total;
  }

  calls() {
    const self = this;
    return {
      args_sizes_get: (countAt, sizeAt) => self.writeSizes(self.args, countAt, sizeAt),
      args_get: (pointersAt, bufferAt) => self.writeList(self.args, pointersAt, bufferAt),
      environ_sizes_get: (countAt, sizeAt) => self.writeSizes(self.env, countAt, sizeAt),
      environ_get: (pointersAt, bufferAt) => self.writeList(self.env, pointersAt, bufferAt),

      clock_time_get(id, _precision, at) {
        const now = id === 0 ? Date.now() : performance.now();
        self.view().setBigUint64(at, BigInt(Math.round(now * 1000)) * 1000n, true);
        return E.SUCCESS;
      },
      clock_res_get(_id, at) {
        self.view().setBigUint64(at, 1000n, true);
        return E.SUCCESS;
      },
      random_get(pointer, length) {
        for (let done = 0; done < length; done += 65536) {
          const piece = new Uint8Array(Math.min(65536, length - done));
          crypto.getRandomValues(piece);
          self.bytes(pointer + done, piece.length).set(piece);
        }
        return E.SUCCESS;
      },
      sched_yield: () => E.SUCCESS,
      proc_exit(code) {
        throw new Exit(code);
      },
      poll_oneoff(subscriptions, events, count, countAt) {
        // Only used to wait: wait for the shortest clock, then say so.
        const view = self.view();
        let wait = Infinity;
        for (let i = 0; i < count; i++) {
          const at = subscriptions + 48 * i;
          if (view.getUint8(at + 8) === 0) wait = Math.min(wait, Number(view.getBigUint64(at + 24, true)) / 1e6);
        }
        const until = performance.now() + (Number.isFinite(wait) ? Math.min(wait, 1000) : 0);
        while (performance.now() < until);
        for (let i = 0; i < count; i++) {
          const from = subscriptions + 48 * i;
          const to = events + 32 * i;
          view.setBigUint64(to, view.getBigUint64(from, true), true);
          view.setUint16(to + 8, 0, true);
          view.setUint8(to + 10, view.getUint8(from + 8));
        }
        view.setUint32(countAt, count, true);
        return E.SUCCESS;
      },

      fd_prestat_get(fd, at) {
        if (fd !== 3) return E.BADF;
        const view = self.view();
        view.setUint8(at, 0);
        view.setUint32(at + 4, 1, true);
        return E.SUCCESS;
      },
      fd_prestat_dir_name(fd, pointer, length) {
        if (fd !== 3) return E.BADF;
        self.bytes(pointer, length).set(encoder.encode('/').subarray(0, length));
        return E.SUCCESS;
      },
      fd_fdstat_get(fd, at) {
        const open = self.fds.get(fd);
        if (!open) return E.BADF;
        const view = self.view();
        const stream = open.kind === 'stream';
        view.setUint8(at, stream ? FILETYPE.CHARACTER_DEVICE : open.kind === 'folder' ? FILETYPE.DIRECTORY : FILETYPE.REGULAR_FILE);
        view.setUint16(at + 2, open.append ? FDFLAG_APPEND : 0, true);
        const rights = stream && self.terminal ? RIGHTS_TTY : RIGHTS_ALL;
        view.setBigUint64(at + 8, rights, true);
        view.setBigUint64(at + 16, rights, true);
        return E.SUCCESS;
      },
      fd_fdstat_set_flags: () => E.SUCCESS,
      fd_filestat_get(fd, at) {
        const open = self.fds.get(fd);
        if (!open) return E.BADF;
        if (open.kind === 'stream') return self.writeFilestat(at, FILETYPE.CHARACTER_DEVICE, 0);
        if (open.kind === 'folder') return self.writeFilestat(at, FILETYPE.DIRECTORY, 0);
        return self.writeFilestat(at, FILETYPE.REGULAR_FILE, open.file.size, open.file.modified);
      },
      fd_filestat_set_size(fd, size) {
        const open = self.fds.get(fd);
        if (!open || open.kind !== 'file') return E.BADF;
        if (!open.file.truncate) return E.ROFS;
        open.file.truncate(Number(size));
        return E.SUCCESS;
      },
      fd_filestat_set_times: () => E.SUCCESS,
      path_filestat_set_times: () => E.SUCCESS,
      fd_sync: () => E.SUCCESS,
      fd_datasync: () => E.SUCCESS,
      fd_advise: () => E.SUCCESS,
      fd_allocate: () => E.SUCCESS,

      path_filestat_get(fd, _flags, pointer, length, at) {
        const key = self.path(fd, pointer, length);
        if (key === null) return E.BADF;
        if (self.fs.folders.has(key)) return self.writeFilestat(at, FILETYPE.DIRECTORY, 0);
        const file = self.fs.files.get(key);
        if (!file) return E.NOENT;
        return self.writeFilestat(at, FILETYPE.REGULAR_FILE, file.size, file.modified);
      },
      path_open(fd, _dirflags, pointer, length, oflags, _rights, _inheriting, fdflags, openedAt) {
        const key = self.path(fd, pointer, length);
        if (key === null) return E.BADF;
        let open;
        if (self.fs.folders.has(key)) {
          if (oflags & O.CREAT && oflags & O.EXCL) return E.EXIST;
          open = { kind: 'folder', path: key };
        } else {
          if (oflags & O.DIRECTORY) return self.fs.files.has(key) ? E.NOTDIR : E.NOENT;
          let file = self.fs.files.get(key);
          if (file && oflags & O.CREAT && oflags & O.EXCL) return E.EXIST;
          if (!file) {
            if (!(oflags & O.CREAT)) return E.NOENT;
            if (!self.fs.parentExists(key)) return E.NOENT;
            file = self.fs.place(key, new MemoryFile());
            file.changed = true;
          } else if (oflags & O.TRUNC) {
            // A file that cannot be changed is replaced, not changed.
            if (!file.truncate) file = self.fs.place(key, new MemoryFile());
            file.truncate(0);
          }
          open = { kind: 'file', file, key, position: 0, append: Boolean(fdflags & FDFLAG_APPEND) };
        }
        const opened = self.nextFd++;
        self.fds.set(opened, open);
        self.view().setUint32(openedAt, opened, true);
        return E.SUCCESS;
      },
      fd_close(fd) {
        return self.fds.delete(fd) ? E.SUCCESS : E.BADF;
      },
      fd_read(fd, iovs, count, doneAt) {
        const open = self.fds.get(fd);
        if (!open) return E.BADF;
        if (open.kind === 'folder') return E.ISDIR;
        let total = 0;
        if (open.kind === 'file') {
          total = self.eachBuffer(iovs, count, (target) => {
            const done = open.file.readInto(target, open.position);
            open.position += done;
            return done;
          });
        }
        self.view().setUint32(doneAt, total, true);
        return E.SUCCESS;
      },
      fd_pread(fd, iovs, count, offset, doneAt) {
        const open = self.fds.get(fd);
        if (!open || open.kind !== 'file') return E.BADF;
        let position = Number(offset);
        const total = self.eachBuffer(iovs, count, (target) => {
          const done = open.file.readInto(target, position);
          position += done;
          return done;
        });
        self.view().setUint32(doneAt, total, true);
        return E.SUCCESS;
      },
      fd_write(fd, iovs, count, doneAt) {
        const open = self.fds.get(fd);
        if (!open) return E.BADF;
        if (open.kind === 'folder') return E.ISDIR;
        let total;
        if (open.kind === 'stream') {
          const sink = self.out[fd];
          total = self.eachBuffer(iovs, count, (source) => {
            if (sink) sink(source.slice());
            return source.length;
          });
        } else {
          if (!open.file.write) {
            // First write to a file that cannot be changed: work on a copy.
            const copy = new Uint8Array(open.file.size);
            open.file.readInto(copy, 0);
            open.file = self.fs.place(open.key, new MemoryFile(copy));
          }
          total = self.eachBuffer(iovs, count, (source) => {
            if (open.append) open.position = open.file.size;
            open.file.write(source, open.position);
            open.position += source.length;
            return source.length;
          });
        }
        self.view().setUint32(doneAt, total, true);
        return E.SUCCESS;
      },
      fd_pwrite(fd, iovs, count, offset, doneAt) {
        const open = self.fds.get(fd);
        if (!open || open.kind !== 'file') return E.BADF;
        if (!open.file.write) return E.ROFS;
        let position = Number(offset);
        const total = self.eachBuffer(iovs, count, (source) => {
          open.file.write(source, position);
          position += source.length;
          return source.length;
        });
        self.view().setUint32(doneAt, total, true);
        return E.SUCCESS;
      },
      fd_seek(fd, offset, whence, positionAt) {
        const open = self.fds.get(fd);
        if (!open) return E.BADF;
        if (open.kind !== 'file') return E.SPIPE;
        const base = whence === 0 ? 0 : whence === 1 ? open.position : open.file.size;
        const position = base + Number(offset);
        if (position < 0) return E.INVAL;
        open.position = position;
        self.view().setBigUint64(positionAt, BigInt(position), true);
        return E.SUCCESS;
      },
      fd_tell(fd, positionAt) {
        const open = self.fds.get(fd);
        if (!open) return E.BADF;
        if (open.kind !== 'file') return E.SPIPE;
        self.view().setBigUint64(positionAt, BigInt(open.position), true);
        return E.SUCCESS;
      },
      fd_readdir(fd, pointer, length, cookie, usedAt) {
        const open = self.fds.get(fd);
        if (!open || open.kind !== 'folder') return E.BADF;
        const entries = self.fs.entries(open.path);
        const buffer = self.bytes(pointer, length);
        let used = 0;
        for (let i = Number(cookie); i < entries.length && used < length; i++) {
          const name = encoder.encode(entries[i].name);
          const entry = new Uint8Array(24 + name.length);
          const view = new DataView(entry.buffer);
          view.setBigUint64(0, BigInt(i + 1), true);
          view.setBigUint64(8, 0n, true);
          view.setUint32(16, name.length, true);
          view.setUint8(20, entries[i].folder ? FILETYPE.DIRECTORY : FILETYPE.REGULAR_FILE);
          entry.set(name, 24);
          // An entry that does not fit is cut; the program asks again.
          const take = Math.min(entry.length, length - used);
          buffer.set(entry.subarray(0, take), used);
          used += take;
        }
        self.view().setUint32(usedAt, used, true);
        return E.SUCCESS;
      },

      path_create_directory(fd, pointer, length) {
        const key = self.path(fd, pointer, length);
        if (key === null) return E.BADF;
        if (self.fs.folders.has(key) || self.fs.files.has(key)) return E.EXIST;
        if (!self.fs.parentExists(key)) return E.NOENT;
        self.fs.folders.add(key);
        return E.SUCCESS;
      },
      path_remove_directory(fd, pointer, length) {
        const key = self.path(fd, pointer, length);
        if (key === null) return E.BADF;
        if (!self.fs.folders.has(key)) return self.fs.files.has(key) ? E.NOTDIR : E.NOENT;
        if (self.fs.entries(key).length > 0) return E.NOTEMPTY;
        if (key !== '') self.fs.folders.delete(key);
        return E.SUCCESS;
      },
      path_unlink_file(fd, pointer, length) {
        const key = self.path(fd, pointer, length);
        if (key === null) return E.BADF;
        if (self.fs.folders.has(key)) return E.ISDIR;
        if (!self.fs.files.delete(key)) return E.NOENT;
        (self.fs.removed ??= new Set()).add(key);
        return E.SUCCESS;
      },
      path_rename(fromFd, fromPointer, fromLength, toFd, toPointer, toLength) {
        const from = self.path(fromFd, fromPointer, fromLength);
        const to = self.path(toFd, toPointer, toLength);
        if (from === null || to === null) return E.BADF;
        if (!self.fs.parentExists(to)) return E.NOENT;
        const file = self.fs.files.get(from);
        if (file) {
          if (self.fs.folders.has(to)) return E.ISDIR;
          self.fs.files.delete(from);
          (self.fs.removed ??= new Set()).add(from);
          self.fs.files.set(to, file);
          file.changed = true;
          return E.SUCCESS;
        }
        if (!self.fs.folders.has(from)) return E.NOENT;
        // A folder: everything below it moves along.
        const moved = (key) => (key === from ? to : key.startsWith(from + '/') ? to + key.slice(from.length) : null);
        for (const key of [...self.fs.folders]) {
          const target = moved(key);
          if (target !== null) {
            self.fs.folders.delete(key);
            self.fs.folders.add(target);
          }
        }
        for (const [key, entry] of [...self.fs.files]) {
          const target = moved(key);
          if (target !== null) {
            self.fs.files.delete(key);
            (self.fs.removed ??= new Set()).add(key);
            self.fs.files.set(target, entry);
            entry.changed = true;
          }
        }
        return E.SUCCESS;
      },
      path_readlink: () => E.INVAL,
    };
  }

  /** What the module imports; calls this host does not know answer "not supported". */
  imports(module) {
    const known = this.calls();
    const wasi = {};
    const given = { wasi_snapshot_preview1: wasi };
    for (const wanted of WebAssembly.Module.imports(module)) {
      if (wanted.module === 'wasi_snapshot_preview1') wasi[wanted.name] = known[wanted.name] ?? (() => E.NOSYS);
      else if (wanted.module === 'env' && wanted.name === 'memory') given.env = { memory: this.memory };
      else if (wanted.module === 'wasi' && wanted.name === 'thread-spawn') {
        // Without a way to start threads the program is told so, and
        // does its work on the one thread it has.
        given.wasi = { 'thread-spawn': (argument) => (this.spawn ? this.spawn(argument) : -E.NOSYS) };
      }
    }
    return given;
  }

  /** Run one thread of the program: it returns when the thread ends. */
  startThread(instance, thread, argument) {
    instance.exports.wasi_thread_start(thread, argument);
  }

  /** Run the program to its end and return its exit status. */
  start(instance) {
    this.memory ??= instance.exports.memory;
    try {
      instance.exports._start();
      return 0;
    } catch (error) {
      if (error instanceof Exit) return error.code;
      throw error;
    }
  }
}
