// Threads for the program in a browser.
//
// A program built for threads (wasm32-wasip1-threads) does its long work
// on several threads that share one memory. In a browser every thread is
// a worker. The workers are started before the program runs and wait;
// when the program asks for a thread, one of them is woken through a few
// numbers in memory they all see, without a message having to be
// delivered. The asking thread can therefore go on at once, as the
// program expects.
//
// This works only where the browser allows memory to be shared: on a page
// that is "cross-origin isolated" (see sw.js).

/** Whether memory can be shared between workers here. */
export function threadsPossible() {
  return typeof SharedArrayBuffer === 'function' && globalThis.crossOriginIsolated !== false;
}

/** How many threads to give the program on this computer. */
export function usualThreads() {
  const cores = globalThis.navigator?.hardwareConcurrency ?? 4;
  return Math.max(1, Math.min(cores, 32));
}

// ---------------------------------------------------------------- memory

/** Read an unsigned LEB128 number; returns [value, next position]. */
function leb(bytes, at) {
  let value = 0;
  let shift = 0;
  for (;;) {
    const byte = bytes[at++];
    value += (byte & 0x7f) * 2 ** shift;
    if ((byte & 0x80) === 0) return [value, at];
    shift += 7;
  }
}

/**
 * The memory a compiled program asks its host for: `{ initial, maximum }`
 * in pages of 64 KB, or `null` when it brings its own. Read from the
 * import section of the file, because a browser does not tell.
 */
export function memoryWanted(bytes) {
  let at = 8;
  while (at < bytes.length) {
    const id = bytes[at++];
    let size;
    [size, at] = leb(bytes, at);
    if (id !== 2) {
      at += size;
      continue;
    }
    let count;
    [count, at] = leb(bytes, at);
    for (let i = 0; i < count; i++) {
      for (let name = 0; name < 2; name++) {
        let length;
        [length, at] = leb(bytes, at);
        at += length;
      }
      const kind = bytes[at++];
      if (kind === 0) [, at] = leb(bytes, at);
      else if (kind === 3) at += 2;
      else if (kind === 4) [, at] = leb(bytes, at + 1);
      else {
        if (kind === 1) at += 1;
        const flags = bytes[at++];
        let initial;
        let maximum = null;
        [initial, at] = leb(bytes, at);
        if (flags & 1) [maximum, at] = leb(bytes, at);
        if (kind === 2) return { initial, maximum };
      }
    }
    return null;
  }
  return null;
}

/**
 * A shared memory for a program that wants `{ initial, maximum }`. As
 * much room to grow as the program allows, or less where the browser
 * cannot promise that much.
 */
export function sharedMemory(wanted) {
  let maximum = wanted.maximum ?? 65536;
  for (;;) {
    try {
      return new WebAssembly.Memory({ initial: wanted.initial, maximum, shared: true });
    } catch (error) {
      if (maximum <= Math.max(wanted.initial, 8192)) throw error;
      maximum = Math.max(wanted.initial, Math.floor(maximum / 2));
    }
  }
}

// ---------------------------------------------------------------- waking threads

// The numbers all workers see. First the number of the last thread
// started; then three per waiting worker: its state, and the number and
// the argument of the thread it is to run.
const HEAD = 1;
const PER_WORKER = 3;
const WAITING = 0;
const TAKEN = 1;
const GO = 2;
const EAGAIN = 6;

/** The shared numbers for `workers` waiting workers. */
export function controlFor(workers) {
  return new Int32Array(new SharedArrayBuffer(4 * (HEAD + PER_WORKER * workers)));
}

const workersOf = (control) => (control.length - HEAD) / PER_WORKER;

/**
 * What the program calls to start a thread: wakes a waiting worker and
 * answers with the number of the new thread, or with a negative error
 * number when no worker is left.
 */
export function spawner(control) {
  return (argument) => {
    for (let worker = 0; worker < workersOf(control); worker++) {
      const at = HEAD + PER_WORKER * worker;
      if (Atomics.compareExchange(control, at, WAITING, TAKEN) !== WAITING) continue;
      const thread = Atomics.add(control, 0, 1) + 1;
      Atomics.store(control, at + 1, thread);
      Atomics.store(control, at + 2, argument);
      Atomics.store(control, at, GO);
      Atomics.notify(control, at);
      return thread;
    }
    return -EAGAIN;
  };
}

/** Wait, as worker number `worker`, until a thread is to be run. */
export function nextThread(control, worker) {
  const at = HEAD + PER_WORKER * worker;
  for (;;) {
    const state = Atomics.load(control, at);
    if (state === GO) return { thread: Atomics.load(control, at + 1), argument: Atomics.load(control, at + 2) };
    Atomics.wait(control, at, state);
  }
}

/** Say that worker number `worker` is free again. */
export function threadEnded(control, worker) {
  Atomics.store(control, HEAD + PER_WORKER * worker, WAITING);
}
