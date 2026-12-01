// A worker of the threaded program under node (see threads.test.mjs):
// either the thread that runs the program, or one of the threads that
// wait to be given work. In a browser, js/worker.js plays both parts.
import { parentPort, workerData } from 'node:worker_threads';

import { runProgram, serveThreads } from '../js/program.js';
import { FileSystem, MemoryFile } from '../js/wasi.js';

const text = new TextDecoder();
const stderr = (bytes) => parentPort.postMessage({ type: 'text', text: text.decode(bytes) });

if (workerData.part === 'thread') {
  serveThreads({
    ...workerData,
    stdout: () => {},
    stderr,
    ready: () => parentPort.postMessage({ type: 'ready' }),
    failed: (crash) => parentPort.postMessage({ type: 'broke', crash }),
  });
} else {
  const fs = new FileSystem();
  for (const [path, bytes] of workerData.files) fs.put(path, new MemoryFile(bytes));
  const result = await runProgram({ ...workerData, env: { COLUMNS: '96' }, fs, stdout: () => {}, stderr });
  const written = [...fs.files].filter(([, file]) => file.changed).map(([path, file]) => [path, file.bytes().slice()]);
  parentPort.postMessage({ type: 'done', result, written });
}
