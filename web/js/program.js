// Running the program, or one of its threads, where the caller is: in a
// worker of the page, or under node in the tests.

import { threadEnded, nextThread, spawner } from './threads.js';
import { FileSystem, MemoryFile, Wasi } from './wasi.js';

/**
 * Run the program to its end. With `shared` (`{ memory, control, threads }`)
 * it may start threads, which wait in workers that `serveThreads` runs.
 * Returns `{ code, crash }`: the exit status, or why the run broke off.
 */
export async function runProgram({ module, args, env = {}, fs, stdout, stderr, shared = null }) {
  const wasi = new Wasi({
    args: ['immunediscover', ...args],
    env: shared ? { ...env, RAYON_NUM_THREADS: String(shared.threads) } : env,
    fs,
    stdout,
    stderr,
    memory: shared?.memory ?? null,
    spawn: shared ? spawner(shared.control) : null,
  });
  try {
    const instance = await WebAssembly.instantiate(module, wasi.imports(module));
    return { code: wasi.start(instance), crash: null };
  } catch (error) {
    return { code: null, crash: String(error && error.message ? error.message : error) };
  }
}

/**
 * What a run left in its file system: the files it wrote, each as a copy
 * of its bytes (`{ path, bytes }`), and the paths it removed. A file the
 * run made and removed again (a `.part` file it renamed, the lock of its
 * result) was not there before and is not there after: it is neither.
 */
export function leftBehind(fs) {
  const written = [];
  for (const [path, file] of fs.files) {
    if (file instanceof MemoryFile && file.changed) written.push({ path, bytes: file.bytes().slice() });
  }
  const removed = [...(fs.removed ?? [])].filter((path) => fs.given.has(path) && !fs.files.has(path));
  return { written, removed };
}

/**
 * Be one of the waiting workers: get ready, say so, then run every thread
 * this worker is woken for. Does not return while the program runs; the
 * worker is ended from outside. `failed(message)` is called when a thread
 * breaks off.
 *
 * A thread computes. It may write messages, but it has no files: those
 * belong to the thread that started the program.
 */
export async function serveThreads({ module, memory, control, worker, stdout, stderr, ready, failed }) {
  const wasi = new Wasi({ fs: new FileSystem(), stdout, stderr, memory, spawn: spawner(control) });
  const instance = await WebAssembly.instantiate(module, wasi.imports(module));
  ready();
  for (;;) {
    const { thread, argument } = nextThread(control, worker);
    try {
      wasi.startThread(instance, thread, argument);
    } catch (error) {
      failed(String(error && error.message ? error.message : error));
      return;
    }
    threadEnded(control, worker);
  }
}
