// The engine of the page (engine.js) under node: the program compiled to
// WebAssembly, run on one thread where the tests are, on the files the
// page gives it. It answers as the engine does, with what the worker
// would send (program.js `leftBehind`).

import { readFile } from 'node:fs/promises';

import { Engine } from '../js/engine.js';
import { leftBehind, runProgram } from '../js/program.js';
import { FileSystem, MemoryFile } from '../js/wasi.js';

export class NodeEngine {
  /** The engine with the program of web/bin (scripts/web-app.sh build). */
  static async load() {
    const bytes = await readFile(new URL('../bin/immunediscover.wasm', import.meta.url));
    return new NodeEngine(await WebAssembly.compile(bytes));
  }

  constructor(module) {
    this.module = module;
    /** the command lines it was given, in order */
    this.ran = [];
    this.running = null;
    /** what a run waits for before the program starts, for the tests that do something meanwhile */
    this.before = async () => {};
  }

  /** Run one command, as `Engine.run` does: `files` maps paths to blobs, and there is one run at a time. */
  async run(args, files, onText = () => {}) {
    if (this.running) throw new Error('A command is already running.');
    this.ran.push(args);
    const stopped = new Promise((resolve) => {
      this.running = { stop: () => resolve({ code: null, crash: 'stopped', seconds: 0, files: [], removed: [], threads: 1, why: null }) };
    });
    try {
      return await Promise.race([stopped, this.before(args).then(() => this.#ran(args, files, onText))]);
    } finally {
      this.running = null;
    }
  }

  async #ran(args, files, onText) {
    const fs = new FileSystem();
    for (const [path, blob] of files) fs.put(path, new MemoryFile(new Uint8Array(await blob.arrayBuffer())));
    const decoders = { 1: new TextDecoder(), 2: new TextDecoder() };
    const say = (stream) => (bytes) => onText(decoders[stream].decode(bytes, { stream: true }), stream);
    const started = performance.now();
    const { code, crash } = await runProgram({ module: this.module, args, env: { COLUMNS: '96', TERM: 'xterm' }, fs, stdout: say(1), stderr: say(2) });
    const { written, removed } = leftBehind(fs);
    return {
      code, crash, seconds: (performance.now() - started) / 1000, removed, threads: 1, why: null,
      files: written.map(({ path, bytes }) => ({ path, blob: new Blob([bytes]) })),
    };
  }

  /** The commands and options, as the program describes them. */
  describe() {
    return Engine.prototype.describe.call(this);
  }

  async threadState() {
    return { threads: 1, why: 'no-build' };
  }

  /** The page is told at once that the run was stopped. The program itself is not broken off under node, unless it still waits to start. */
  stop() {
    this.running?.stop();
  }
}

/**
 * What draws the page, for the tests: every function of view.js
 * (`viewOf`) that notes what it was asked to draw, and with `page` the
 * key of the step that was running at the time.
 */
export function viewStub(page = null) {
  const drawn = [];
  const note = (part) => (...args) => {
    drawn.push({ part, args, running: page?.analysis.running ?? null });
    return Promise.resolve();
  };
  const parts = ['all', 'loading', 'analysis', 'steps', 'files', 'plateName', 'runTicked', 'step', 'plate', 'results', 'excluded', 'messages', 'threads', 'show', 'showFile'];
  return { drawn, ...Object.fromEntries(parts.map((part) => [part, note(part)])), threadsNote: null };
}
