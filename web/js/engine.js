// The program, as the page uses it: run a command on a set of files and
// get back what it wrote.
//
// Two builds of the program may be there: one that works on a single
// thread and runs everywhere, and one that spreads long work over the
// cores of the computer. The second needs a browser that lets workers
// share memory (see threads.js and sw.js); where that is not so, or the
// build is missing, the first is used.

import { controlFor, memoryWanted, sharedMemory, threadsPossible, usualThreads } from './threads.js';

async function compiled(url) {
  const answer = await fetch(url);
  if (!answer.ok) throw new Error(`${url}: ${answer.status}`);
  const bytes = new Uint8Array(await answer.arrayBuffer());
  return { module: await WebAssembly.compile(bytes), memory: memoryWanted(bytes) };
}

export class Engine {
  /** `single` and `threaded` are where the two builds of the program are. */
  constructor({ single, threaded }) {
    const here = (url) => new URL(url, document.baseURI).href;
    this.single = compiled(here(single));
    // Looked for only where it can be used; a missing file is no error.
    this.threaded = threadsPossible() ? compiled(here(threaded)).catch(() => null) : Promise.resolve(null);
    this.threads = usualThreads();
    this.worker = null;
    this.helpers = [];
    this.running = null;
    this.runs = 0;
  }

  /** How many threads long steps run on: 1 without the threaded build. */
  async threadsUsed() {
    return (await this.threaded) ? this.threads : 1;
  }

  newWorker() {
    const worker = new Worker(new URL('./worker.js', import.meta.url), { type: 'module' });
    worker.onmessage = (message) => this.receive(message.data);
    worker.onerror = (event) => this.broke(event.message || 'The program could not be started.');
    return worker;
  }

  receive(data) {
    if (!this.running || data.id !== this.running.id) return;
    if (data.type === 'text') this.running.onText(data.text, data.stream);
    else if (data.type === 'ready') this.running.ready();
    else if (data.type === 'broke') this.broke(data.crash);
    else if (data.type === 'done') this.finish(data);
  }

  /** A thread or a worker broke off: nothing of the run can be trusted. */
  broke(crash) {
    this.worker?.terminate();
    this.worker = null;
    this.finish({ code: null, crash, seconds: 0, written: [], removed: [] });
  }

  finish(result) {
    // The threads of a finished program wait for work that never comes.
    for (const helper of this.helpers) helper.terminate();
    this.helpers = [];
    const running = this.running;
    this.running = null;
    if (!running) return;
    running.resolve({
      code: result.code,
      crash: result.crash,
      seconds: result.seconds,
      removed: result.removed,
      threads: running.threads,
      files: result.written.map(({ path, bytes }) => ({ path, blob: new Blob([bytes]) })),
    });
  }

  /**
   * Run one command. `files` maps paths to blobs; `onText(text, stream)`
   * receives what the program writes (stream 1: results, 2: messages).
   * Resolves with `{ code, crash, seconds, files, removed, threads }`;
   * `code` is the exit status, or `null` when the run crashed or was
   * stopped. With `quick`, the command is run on one thread without
   * further ado (for questions to the program that take no time).
   */
  async run(args, files, onText = () => {}, { quick = false } = {}) {
    if (this.running) throw new Error('A command is already running.');
    const id = ++this.runs;
    const finished = new Promise((resolve) => {
      this.running = { id, resolve, onText, threads: 1, ready: () => {} };
    });
    const threaded = quick ? null : await this.threaded;
    const build = threaded ?? (await this.single);
    if (!this.running || this.running.id !== id) return finished;
    let shared = null;
    if (threaded) {
      try {
        shared = { memory: sharedMemory(threaded.memory), control: controlFor(this.threads), threads: this.threads };
      } catch {
        // No room for a shared memory: the single thread it is.
        return this.start(id, await this.single, null, args, files, finished);
      }
      // The threads wait before the program starts, so that it finds
      // them the moment it asks.
      let waiting = this.threads;
      const all = new Promise((resolve) => {
        this.running.ready = () => {
          waiting -= 1;
          if (waiting === 0) resolve();
        };
      });
      for (let worker = 0; worker < this.threads; worker++) {
        const helper = this.newWorker();
        this.helpers.push(helper);
        helper.postMessage({ type: 'thread', id, module: build.module, memory: shared.memory, control: shared.control, worker });
      }
      await all;
      if (!this.running || this.running.id !== id) return finished;
      this.running.threads = this.threads;
    }
    return this.start(id, build, shared, args, files, finished);
  }

  start(id, build, shared, args, files, finished) {
    this.worker ??= this.newWorker();
    this.worker.postMessage({ id, module: build.module, args, shared, files: [...files].map(([path, blob]) => ({ path, blob })) });
    return finished;
  }

  /** Stop the running command. What it had written so far is lost. */
  stop() {
    if (!this.running) return;
    this.broke('stopped');
  }

  /** The commands and options, as the program describes them. */
  async describe() {
    let text = '';
    const result = await this.run(['describe'], new Map(), (piece, stream) => {
      if (stream === 1) text += piece;
    }, { quick: true });
    if (result.code !== 0) throw new Error(result.crash || 'The program did not describe its commands.');
    return JSON.parse(text);
  }
}
