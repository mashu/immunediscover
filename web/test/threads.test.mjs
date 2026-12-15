// The build of the program that works on several threads, under node:
// the same waking of waiting workers as in a browser, with node's workers.
//
//   node --test web/test/
//
// Needs web/bin/immunediscover-threads.wasm (scripts/web-app.sh build);
// without it the tests are skipped.

import assert from 'node:assert/strict';
import { existsSync } from 'node:fs';
import { readFile } from 'node:fs/promises';
import { test } from 'node:test';
import { Worker } from 'node:worker_threads';

import { runProgram } from '../js/program.js';
import { controlFor, memoryWanted, sharedMemory, spawner } from '../js/threads.js';
import { FileSystem, MemoryFile } from '../js/wasi.js';

const here = new URL('..', import.meta.url);
const threadedFile = new URL('bin/immunediscover-threads.wasm', here);
const skip = existsSync(threadedFile) ? false : 'web/bin/immunediscover-threads.wasm is not built';

const bytes = skip ? null : new Uint8Array(await readFile(threadedFile));
const threaded = skip ? null : await WebAssembly.compile(bytes);
const single = await WebAssembly.compile(await readFile(new URL('bin/immunediscover.wasm', here)));

async function exampleFiles() {
  const fs = new FileSystem();
  for (const name of ['example/plate.fastq.gz', 'example/indices.tsv', 'db/kiarva/IGHV.fasta']) {
    fs.put(name.split('/').pop(), new MemoryFile(new Uint8Array(await readFile(new URL(name, here)))));
  }
  return fs;
}

/**
 * Run a command on `threads` threads, as the page does: workers that wait
 * for work, and one worker that runs the program. Returns its status,
 * its messages and how many threads it started; what it wrote is added
 * to `fs`. A run that does not end is broken off.
 */
async function onThreads(threads, fs, ...args) {
  const wanted = memoryWanted(bytes);
  const shared = { memory: sharedMemory(wanted), control: controlFor(threads), threads };
  const workers = [];
  const broke = [];
  let messages = '';
  const worker = (data, resolve, reject) => {
    const started = new Worker(new URL('thread-helper.mjs', import.meta.url), { workerData: data });
    started.on('message', (message) => {
      if (message.type === 'text') messages += message.text;
      else if (message.type === 'broke') {
        broke.push(message.crash);
        reject(new Error(`a thread broke off: ${message.crash}`));
      } else resolve(message);
    });
    started.on('error', reject);
    workers.push(started);
  };
  try {
    await Promise.all(Array.from({ length: threads }, (_, number) => new Promise((resolve, reject) => {
      worker({ part: 'thread', module: threaded, memory: shared.memory, control: shared.control, worker: number }, resolve, reject);
    })));
    const files = [...fs.files].map(([path, file]) => [path, file.bytes()]);
    const done = await new Promise((resolve, reject) => {
      const late = setTimeout(() => reject(new Error(`no end after two minutes: ${args.join(' ')}\n${messages}`)), 120000);
      worker({ part: 'program', module: threaded, args, shared, files }, (message) => {
        clearTimeout(late);
        resolve(message);
      }, (error) => {
        clearTimeout(late);
        reject(error);
      });
    });
    for (const [path, written] of done.written) fs.put(path, new MemoryFile(written));
    // The memory has one size from start to end: nothing grows under the threads.
    assert.equal(shared.memory.buffer.byteLength / 65536, wanted.initial);
    return { ...done.result, messages, started: Atomics.load(shared.control, 0), broke };
  } finally {
    await Promise.all(workers.map((started) => started.terminate()));
  }
}

async function onOneThread(fs, ...args) {
  return runProgram({ module: single, args, env: { COLUMNS: '96' }, fs, stdout: () => {}, stderr: () => {} });
}

const unpacked = async (fs, path) => {
  const stream = new Blob([fs.files.get(path).bytes()]).stream();
  const plain = path.endsWith('.gz') ? stream.pipeThrough(new DecompressionStream('gzip')) : stream;
  return new Response(plain).text();
};

test('the program asks for a shared memory and says how much', { skip }, async () => {
  // One size from the start, just under 4 GB: a memory that grows while
  // threads work in it is not safe in every browser.
  const wanted = memoryWanted(bytes);
  assert.deepEqual(wanted, { initial: 65535, maximum: 65535 });
  assert.equal(sharedMemory(wanted).buffer.constructor.name, 'SharedArrayBuffer');
  // The build for one thread brings its own memory.
  assert.equal(memoryWanted(new Uint8Array(await readFile(new URL('bin/immunediscover.wasm', here)))), null);
});

test('a thread is given to a waiting worker, and refused when none is left', () => {
  const control = controlFor(2);
  const spawn = spawner(control);
  assert.equal(spawn(111), 1);
  assert.equal(spawn(222), 2);
  assert.equal(spawn(333), -6);
  assert.deepEqual([...control], [2, 2, 1, 111, 2, 2, 222]);
});

test('on four threads every step gives the tables it gives on one', { skip }, async () => {
  const many = await exampleFiles();
  const one = await exampleFiles();
  const steps = [
    ['preprocess', 'demultiplex', 'plate.fastq.gz', 'indices.tsv', 'reads.tsv', '--no-log'],
    ['search', 'exact', 'reads.tsv.gz', 'IGHV.fasta', 'known.tsv', '--gene', 'V', '--no-log'],
    ['discover', 'alleles', 'reads.tsv.gz', 'IGHV.fasta', 'alleles.tsv', '--gene', 'V', '--no-log'],
    ['search', 'heptamer', 'reads.tsv.gz', 'IGHV.fasta', 'hept.tsv', 'hept-summary.tsv', '--no-log'],
    ['search', 'nearest', 'reads.tsv.gz', 'IGHV.fasta', 'nearest.tsv', '--no-log'],
    ['analyze', 'genotype', 'alleles.tsv.gz', 'genotypes.tsv', '--no-log'],
  ];
  let startedInAll = 0;
  for (const step of steps) {
    const result = await onThreads(4, many, ...step);
    assert.equal(result.crash, null, `${step.join(' ')}: ${result.crash}\n${result.messages}`);
    assert.equal(result.code, 0, `${step.join(' ')}\n${result.messages}`);
    assert.deepEqual(result.broke, [], step.join(' '));
    startedInAll += result.started;
    assert.equal((await onOneThread(one, ...step)).code, 0, step.join(' '));
  }
  // The steps with long work did start their threads.
  assert.ok(startedInAll >= 4, `threads started: ${startedInAll}`);
  for (const path of ['reads.tsv.gz', 'reads.tsv.wells.tsv', 'known.tsv.gz', 'alleles.tsv.gz', 'hept.tsv.gz', 'hept-summary.tsv', 'nearest.tsv', 'genotypes.tsv']) {
    assert.ok(many.files.has(path), path);
    assert.equal(await unpacked(many, path), await unpacked(one, path), path);
  }
});

test('the aligner says how many threads it used', { skip }, async () => {
  const fs = await exampleFiles();
  assert.equal((await onThreads(3, fs, 'preprocess', 'demultiplex', 'plate.fastq.gz', 'indices.tsv', 'reads.tsv', '--no-log')).code, 0);
  const found = await onThreads(3, fs, 'discover', 'alleles', 'reads.tsv.gz', 'IGHV.fasta', 'alleles.tsv', '--gene', 'V', '--no-log');
  assert.equal(found.code, 0, found.messages);
  assert.equal(found.started, 3);
});
