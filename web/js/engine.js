// The program, as the page uses it: run a command on a set of files and
// get back what it wrote.

export class Engine {
  /** `url` is where the compiled program (immunediscover.wasm) is. */
  constructor(url) {
    this.url = new URL(url, document.baseURI).href;
    this.worker = null;
    this.running = null;
    this.runs = 0;
  }

  start() {
    this.worker = new Worker(new URL('./worker.js', import.meta.url), { type: 'module' });
    this.worker.onmessage = (message) => this.receive(message.data);
    this.worker.onerror = (event) => {
      this.finish({ code: null, crash: event.message || 'The program could not be started.', seconds: 0, written: [], removed: [] });
    };
  }

  receive(data) {
    if (!this.running || data.id !== this.running.id) return;
    if (data.type === 'text') this.running.onText(data.text, data.stream);
    else if (data.type === 'done') this.finish(data);
  }

  finish(result) {
    const running = this.running;
    this.running = null;
    if (!running) return;
    running.resolve({
      code: result.code,
      crash: result.crash,
      seconds: result.seconds,
      removed: result.removed,
      files: result.written.map(({ path, bytes }) => ({ path, blob: new Blob([bytes]) })),
    });
  }

  /**
   * Run one command. `files` maps paths to blobs; `onText(text, stream)`
   * receives what the program writes (stream 1: results, 2: messages).
   * Resolves with `{ code, crash, seconds, files, removed }`; `code` is
   * the exit status, or `null` when the run crashed or was stopped.
   */
  run(args, files, onText = () => {}) {
    if (this.running) return Promise.reject(new Error('A command is already running.'));
    if (!this.worker) this.start();
    const id = ++this.runs;
    return new Promise((resolve) => {
      this.running = { id, resolve, onText };
      this.worker.postMessage({ id, url: this.url, args, files: [...files].map(([path, blob]) => ({ path, blob })) });
    });
  }

  /** Stop the running command. What it had written so far is lost. */
  stop() {
    if (!this.running) return;
    this.worker.terminate();
    this.worker = null;
    this.finish({ code: null, crash: 'stopped', seconds: 0, written: [], removed: [] });
  }

  /** The commands and options, as the program describes them. */
  async describe() {
    let text = '';
    const result = await this.run(['describe'], new Map(), (piece, stream) => {
      if (stream === 1) text += piece;
    });
    if (result.code !== 0) throw new Error(result.crash || 'The program did not describe its commands.');
    return JSON.parse(text);
  }
}
