// Runs the program, away from the page so that the page stays responsive.
//
// The page sends the compiled program, a command line and the files it
// may read (as blobs: a file the user picked stays on the disk and is
// read from there). The worker answers with what the program writes while
// it runs and, at the end, with the files it made.
//
// The same script serves as one of the program's threads when the page
// asks for that instead (see threads.js).

import { runProgram, serveThreads } from './program.js';
import { REMOTE } from './database.js';
import { BlobFile, FileSystem, MemoryFile, RemoteFile } from './wasi.js';

function speaker(id) {
  const text = { 1: new TextDecoder(), 2: new TextDecoder() };
  return (stream) => (bytes) => self.postMessage({ type: 'text', id, stream, text: text[stream].decode(bytes, { stream: true }) });
}

async function run({ id, module, args, files, shared }) {
  const fs = new FileSystem();
  // A blob that stands for a file on a server holds its address.
  for (const { path, blob } of files) fs.put(path, blob.type === REMOTE ? new RemoteFile(await blob.text()) : new BlobFile(blob));
  const say = speaker(id);
  const started = performance.now();
  const { code, crash } = await runProgram({
    module,
    args,
    env: { COLUMNS: '96', TERM: 'xterm' },
    fs,
    stdout: say(1),
    stderr: say(2),
    shared,
  });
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
  const data = message.data;
  if (data.type === 'thread') {
    const say = speaker(data.id);
    serveThreads({
      ...data,
      stdout: say(1),
      stderr: say(2),
      ready: () => self.postMessage({ type: 'ready', id: data.id }),
      failed: (crash) => self.postMessage({ type: 'broke', id: data.id, crash }),
    }).catch((error) => self.postMessage({ type: 'broke', id: data.id, crash: String(error) }));
    return;
  }
  run(data).catch((error) => {
    self.postMessage({ type: 'done', id: data.id, code: null, crash: String(error), seconds: 0, written: [], removed: [] });
  });
};
