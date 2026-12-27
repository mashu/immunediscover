// The page's way of keeping analyses (kept.js) against the folder of a
// real `immunediscover serve --work-dir`. `tests/serve.rs` starts the
// server and runs this script with node:
//
//   node web/test/kept-served.mjs <port> <folder of the analyses>
//
// It ends with code 0 when everything holds, and says what did not
// otherwise. It is no `*.test.mjs`: without a server it has nothing to
// run against.

import assert from 'node:assert/strict';
import fs from 'node:fs';
import path from 'node:path';
import { ChangedElsewhere, Kept, ServedFolder, filesToKeep, isSent } from '../js/kept.js';

const [port, workdir] = process.argv.slice(2);
const address = `http://127.0.0.1:${port}/workdir/`;
const blob = (text) => new Blob([text]);
const onDisk = (id, ...parts) => path.join(workdir, id, 'files', ...parts);
const keep = (files) => filesToKeep(files, { own: ['database', 'genome'], copied: (file) => isSent(file) });

// What "Find new alleles" leaves: its work files in `.immunediscover/`,
// beside its table. The work files are not kept, and the rest is.
{
  const id = '2026-12-15-100000-alleles';
  const page = new Kept(new ServedFolder(address));
  const files = keep([
    { path: 'demux.tsv.gz', blob: blob('demultiplexed'), from: 'demux', added: 1 },
    { path: '.immunediscover/alleles/27f16c782781cac1/IGHV-with-flanks.fasta', blob: blob('>a\nACGT\n'), from: 'alleles', added: 2 },
    { path: 'alleles.tsv.gz', blob: blob('new alleles'), from: 'alleles', added: 3 },
    { path: 'IGHV.fasta', blob: blob('>IGHV1-2*02\nACGT\n'), from: 'database', added: 0 },
  ]);
  assert.deepEqual(files.map((file) => file.path), ['demux.tsv.gz', 'alleles.tsv.gz']);
  await page.save(id, { name: 'plate', steps: ['demux', 'alleles'] }, files);
  const [listed] = await new Kept(new ServedFolder(address)).list();
  assert.deepEqual([listed.id, listed.steps], [id, ['demux', 'alleles']]);
  const opened = await new Kept(new ServedFolder(address)).open(id);
  assert.deepEqual(opened.files.map((file) => file.path), ['demux.tsv.gz', 'alleles.tsv.gz']);
  assert.deepEqual(opened.missing, []);
  assert.equal(fs.existsSync(path.join(workdir, id, 'files', '.immunediscover')), false);
}

// Files lie in the folder under the names the page shows them by; a
// name the folder does not take is named in the description, and the
// rest of the analysis is kept.
{
  const id = '2026-12-15-100100-names';
  const longest = '名'.repeat(85);
  const longer = '名'.repeat(86);
  const files = keep([
    { path: 'plate 1 (run A).fastq.gz', blob: blob('reads'), from: 'you', added: 1 },
    { path: 'split/donor-01.fastq.gz', blob: blob('donor 1'), from: 'split', added: 2 },
    { path: longest, blob: blob('255 bytes'), from: 'you', added: 3 },
    { path: `${longer}.tsv`, blob: blob('too long'), from: 'you', added: 4 },
  ]);
  assert.deepEqual(files.map((file) => [file.copied, file.why ?? null]), [[true, null], [true, null], [true, null], [false, 'name']]);
  await new Kept(new ServedFolder(address)).save(id, { name: 'names', steps: [] }, files);
  assert.equal(fs.readFileSync(onDisk(id, 'plate 1 (run A).fastq.gz'), 'utf8'), 'reads');
  assert.equal(fs.readFileSync(onDisk(id, 'split', 'donor-01.fastq.gz'), 'utf8'), 'donor 1');
  assert.equal(fs.readFileSync(onDisk(id, longest), 'utf8'), '255 bytes');
  const opened = await new Kept(new ServedFolder(address)).open(id);
  assert.deepEqual(opened.files.map((file) => file.path), ['plate 1 (run A).fastq.gz', 'split/donor-01.fastq.gz', longest]);
  assert.deepEqual(opened.missing.map((file) => [file.path, file.why]), [[`${longer}.tsv`, 'name']]);
}

// A file that could not be read once, and one that was too large to be
// sent, stay part of the analysis when it is kept again.
{
  const id = '2026-12-15-100200-lost';
  await new Kept(new ServedFolder(address)).save(id, { name: 'plate', steps: ['exact', 'alleles'] }, [
    { path: 'reads.fastq.gz', blob: blob('large'), from: 'you', added: 1, copied: false, why: 'large' },
    { path: 'exact.tsv.gz', blob: blob('known alleles'), from: 'exact', added: 2, copied: true },
    { path: 'alleles.tsv.gz', blob: blob('new alleles'), from: 'alleles', added: 3, copied: true },
  ]);
  let dropped = false;
  const ask = (url, asked) => {
    if (!dropped && String(url).endsWith('alleles.tsv.gz') && !asked?.method) {
      dropped = true;
      return Promise.reject(new TypeError('Failed to fetch'));
    }
    return fetch(url, asked);
  };
  const page = new Kept(new ServedFolder(address, ask));
  const opened = await page.open(id);
  assert.deepEqual(opened.files.map((file) => file.path), ['exact.tsv.gz']);
  assert.deepEqual(opened.missing.map((file) => [file.path, file.why]), [['reads.fastq.gz', 'large'], ['alleles.tsv.gz', 'unread']]);
  assert.equal(opened.missing[1].error, 'the server of this page does not answer');
  // A change on the page keeps what the page holds, and what it did not get stays named.
  await page.save(id, opened.about, opened.files.map((file) => ({ ...file, copied: true })));
  const again = await new Kept(new ServedFolder(address)).open(id);
  assert.deepEqual(again.files.map((file) => file.path), ['exact.tsv.gz', 'alleles.tsv.gz']);
  assert.deepEqual(again.missing.map((file) => [file.path, file.why]), [['reads.fastq.gz', 'large']]);
}

// Two browsers on one analysis: the one that keeps second writes nothing
// and is told, and what the first kept stays as it was.
{
  const id = '2026-12-15-100300-two';
  await new Kept(new ServedFolder(address)).save(id, { name: 'plate', runs: { exact: { values: { min_count: 5 } } } }, [
    { path: 'exact.tsv', blob: blob('table of min_count 5'), from: 'exact', added: 1, copied: true },
  ]);
  const [a, b] = [new Kept(new ServedFolder(address)), new Kept(new ServedFolder(address))];
  const [fromA, fromB] = [await a.open(id), await b.open(id)];
  await a.save(id, { ...fromA.about, runs: { exact: { values: { min_count: 10 } } } }, [
    { path: 'exact.tsv', blob: blob('table of A (min_count 10)'), from: 'exact', added: 2, copied: true },
  ]);
  await assert.rejects(b.save(id, { ...fromB.about, runs: { exact: { values: { min_count: 3 } } } }, [
    { path: 'exact.tsv', blob: blob('table of B (min_count 3)'), from: 'exact', added: 2, copied: true },
  ]), (error) => error instanceof ChangedElsewhere && !error.deleted);
  const described = JSON.parse(fs.readFileSync(path.join(workdir, id, 'analysis.json'), 'utf8'));
  assert.equal(described.runs.exact.values.min_count, 10);
  // The table that was written again lies in a folder of its own, which the description names; the one it replaced is gone, and nothing is left of what B sent.
  const [table] = described.files;
  assert.match(table.folder, /^files-\d+-[a-z0-9]+$/);
  assert.equal(fs.readFileSync(path.join(workdir, id, table.folder, 'exact.tsv'), 'utf8'), 'table of A (min_count 10)');
  assert.deepEqual(fs.readdirSync(path.join(workdir, id)).sort(), ['analysis.json', 'files', table.folder]);
  assert.equal(fs.existsSync(onDisk(id, 'exact.tsv')), false);
  // Opened again, the second browser keeps its changes.
  const now = await b.open(id);
  await b.save(id, { ...now.about, name: 'plate of B' }, now.files.map((file) => ({ ...file, copied: true })));
  // Deleted by one, the other is told when it keeps.
  await a.remove(id);
  await assert.rejects(b.save(id, now.about, []), (error) => error instanceof ChangedElsewhere && error.deleted);
}

// Two browsers that write the description at the same moment: the one of
// the first is on its way when the second writes its own. The server
// takes one, and the other browser is told.
{
  const id = '2026-12-15-100400-moment';
  const table = (text, added) => [{ path: 'exact.tsv', blob: blob(text), from: 'exact', added, copied: true }];
  const b = new Kept(new ServedFolder(address));
  await b.save(id, { min_count: 5 }, table('table of min_count 5', 1));
  let meanwhile = () => b.save(id, { min_count: 3 }, table('table of B', 2));
  const a = new Kept(new ServedFolder(address, async (url, asked) => {
    if (asked?.method === 'PUT' && url.endsWith('/analysis.json')) await meanwhile();
    return fetch(url, asked);
  }));
  await a.open(id);
  await assert.rejects(a.save(id, { min_count: 10 }, table('table of A', 2)), (error) => error instanceof ChangedElsewhere && !error.deleted);
  const found = await a.open(id);
  assert.deepEqual([found.about.min_count, await found.files[0].blob.text(), found.missing], [3, 'table of B', []]);
  assert.deepEqual(fs.readdirSync(path.join(workdir, id)).sort(), ['analysis.json', 'files', found.about.files[0].folder]);
  // Opened again it is kept, and deleted at that moment it does not come back.
  meanwhile = () => null;
  await a.save(id, { min_count: 10 }, table('table of A', 3));
  meanwhile = () => b.remove(id);
  await assert.rejects(a.save(id, { min_count: 11 }, table('another table of A', 4)), (error) => error instanceof ChangedElsewhere && error.deleted);
  assert.equal(fs.existsSync(path.join(workdir, id)), false);
}

console.log('kept.js and the folder of the server agree');
