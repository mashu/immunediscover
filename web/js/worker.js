// Runs the program, away from the page so that the page stays responsive.
//
// The page sends a command line and the files it may read (as blobs: a
// file the user picked stays on the disk and is read from there). The
// worker answers with what the program writes while it runs and, at the
// end, with the files it made.

import { BlobFile, FileSystem, MemoryFile, Wasi } from './wasi.js';

let program = null;

async function compiled(url) {
  if (!program) {
    program = (async () => {
      try {
        return await WebAssembly.compileStreaming(fetch(url));
      } catch {
        // A server that does not say the file is WebAssembly.
        return WebAssembly.compile(await (await fetch(url)).arrayBuffer());
      }
    })();
  }
  return program;
}

async function run({ id, url, args, files }) {
  const module = await compiled(url);
  const fs = new FileSystem();
  for (const { path, blob } of files) fs.put(path, new BlobFile(blob));
  const text = { 1: new TextDecoder(), 2: new TextDecoder() };
  const say = (stream) => (bytes) => self.postMessage({ type: 'text', id, stream, text: text[stream].decode(bytes, { stream: true }) });
  const wasi = new Wasi({
    args: ['immunediscover', ...args],
    env: { COLUMNS: '96', TERM: 'xterm' },
    fs,
    stdout: say(1),
    stderr: say(2),
  });
  const started = performance.now();
  let code = null;
  let crash = null;
  try {
    const instance = await WebAssembly.instantiate(module, wasi.imports(module));
    code = wasi.start(instance);
  } catch (error) {
    crash = String(error && error.message ? error.message : error);
  }
  const written = [];
  const transfer = [];
  for (const [path, file] of fs.files) {
    if (file instanceof MemoryFile && file.changed) {
      const bytes = file.bytes().slice();
      written.push({ path, bytes });
      transfer.push(bytes.buffer);
    }
  }
  const removed = [...(fs.removed ?? [])].filter((path) => !fs.files.has(path));
  self.postMessage(
    { type: 'done', id, code, crash, seconds: (performance.now() - started) / 1000, written, removed },
    transfer,
  );
}

self.onmessage = (message) => {
  run(message.data).catch((error) => {
    self.postMessage({ type: 'done', id: message.data.id, code: null, crash: String(error), seconds: 0, written: [], removed: [] });
  });
};
