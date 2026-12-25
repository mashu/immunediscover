// Keeping an analysis (kept.js) when something goes wrong: a save is
// broken off, two browsers keep one analysis at the same time, a file is
// not the one that was kept. An analysis is there as a whole, as it was
// kept last, or the page says what is not. How analyses are kept when
// nothing goes wrong is in app.test.mjs.
//
//   node --test web/test/

import assert from 'node:assert/strict';
import { test } from 'node:test';

import { ChangedElsewhere, Kept, MemoryFolder, ServedFolder, whyNotKept } from '../js/kept.js';
import { folderServer } from './folder-server.mjs';
import { Watched, gate, until } from './meanwhile.mjs';

/** What is kept in `folder` of the analysis `id`, read by a page that knows nothing yet. */
const keptOf = async (folder, id) => new Kept(folder).open(id);
const table = (path, text, added) => ({ path, blob: new Blob([text]), from: 'alleles', added, copied: true });
const textsOf = async (found) => Object.fromEntries(await Promise.all(found.files.map(async (file) => [file.path, await file.blob.text()])));

test('a save that is broken off leaves the analysis as it was kept', async () => {
  const folder = new MemoryFolder();
  const before = [table('alleles.tsv', 'alleles of 5', 1), table('genotypes.tsv', 'genotypes of 5', 2)];
  await new Kept(folder).save('plate', { minimum: 5 }, before);
  const after = [table('alleles.tsv', 'alleles of 10', 3), table('genotypes.tsv', 'genotypes of 10', 4)];
  // The storage is full at the second table, or the tab was closed there.
  let writes = 0;
  const page = new Kept(new Watched(folder, { write: () => { if (++writes === 2) throw new Error('the storage is full'); } }));
  await page.open('plate');
  await assert.rejects(page.save('plate', { minimum: 10 }, after), /the storage is full/);

  const found = await keptOf(folder, 'plate');
  assert.equal(found.about.minimum, 5);
  assert.deepEqual(await textsOf(found), { 'alleles.tsv': 'alleles of 5', 'genotypes.tsv': 'genotypes of 5' });
  assert.deepEqual(found.missing, []);
  // What it had written is gone again, and the page keeps the analysis once there is room.
  assert.deepEqual((await (await folder.folder('plate')).names()).sort(), ['analysis.json', 'files']);
  await page.save('plate', { minimum: 10 }, after);
  const now = await keptOf(folder, 'plate');
  assert.equal(now.about.minimum, 10);
  assert.deepEqual(await textsOf(now), { 'alleles.tsv': 'alleles of 10', 'genotypes.tsv': 'genotypes of 10' });
});

test('of two browsers that keep one analysis at the same time one keeps it whole and the other is told', async () => {
  const folder = new MemoryFolder();
  await new Kept(folder).save('plate', { minimum: 5 }, [table('alleles.tsv', 'alleles of 5', 1), table('genotypes.tsv', 'genotypes of 5', 2)]);
  const [first, second] = [gate(), gate()];
  const a = new Kept(new Watched(folder, { write: (name) => (name === 'alleles.tsv' ? first.pass() : null) }));
  const b = new Kept(new Watched(folder, { write: (name) => (name === 'alleles.tsv' ? second.pass() : null) }));
  await a.open('plate');
  await b.open('plate');
  // Both have found the analysis as they know it and are sending their files.
  const saves = [
    a.save('plate', { minimum: 1 }, [table('alleles.tsv', 'alleles of 1', 3), table('genotypes.tsv', 'genotypes of 1', 4)]),
    b.save('plate', { minimum: 99 }, [table('alleles.tsv', 'alleles of 99', 3), table('genotypes.tsv', 'genotypes of 5', 2)]),
  ];
  const ended = Promise.allSettled(saves);
  await until(() => first.reached && second.reached);
  first.open();
  await saves[0];
  second.open();
  const [, later] = await ended;
  assert.deepEqual([later.status, later.reason instanceof ChangedElsewhere, later.reason?.deleted], ['rejected', true, false]);
  const found = await keptOf(folder, 'plate');
  assert.equal(found.about.minimum, 1);
  assert.deepEqual(await textsOf(found), { 'alleles.tsv': 'alleles of 1', 'genotypes.tsv': 'genotypes of 1' });
  // Nothing is left of what the second had sent.
  const folders = (await (await folder.folder('plate')).names()).filter((name) => name.startsWith('files-'));
  assert.deepEqual(folders, [...new Set(found.about.files.map((file) => file.folder))]);
});

test('of two browsers that write the description at the same moment one is told, and the other is not written over', async () => {
  const server = folderServer();
  const isDescribing = (address, asked) => asked?.method === 'PUT' && address.endsWith('/analysis.json');
  await new Kept(new ServedFolder('workdir/', server.ask)).save('plate', { minimum: 5 }, [table('alleles.tsv', 'alleles of 5', 1)]);
  const way = gate();
  const a = new Kept(new ServedFolder('workdir/', async (address, asked) => {
    if (isDescribing(address, asked)) await way.pass();
    return server.ask(address, asked);
  }));
  const b = new Kept(new ServedFolder('workdir/', server.ask));
  await a.open('plate');
  await b.open('plate');
  // The description of the first is on its way to the server when the second keeps the analysis.
  const first = a.save('plate', { minimum: 1 }, [table('alleles.tsv', 'alleles of 1', 2)]).then(() => null, (error) => error);
  await until(() => way.reached);
  await b.save('plate', { minimum: 99 }, [table('alleles.tsv', 'alleles of 99', 2)]);
  way.open();
  const told = await first;
  assert.deepEqual([told instanceof ChangedElsewhere, told?.deleted], [true, false]);
  const found = await keptOf(new ServedFolder('workdir/', server.ask), 'plate');
  assert.equal(found.about.minimum, 99);
  assert.deepEqual([await textsOf(found), found.missing], [{ 'alleles.tsv': 'alleles of 99' }, []]);
  // Of the first nothing is left: one table and the description are there.
  assert.equal(server.files.size, 2);
});

test('a description that reaches the server after the page has given up on it finds its files there', async () => {
  const server = folderServer();
  let late = null;
  const page = new Kept(new ServedFolder('workdir/', async (address, asked) => {
    if (late === null && asked?.method === 'PUT' && address.endsWith('/analysis.json') && server.files.has(address)) {
      late = () => server.ask(address, asked);
      throw new TypeError('Failed to fetch');
    }
    return server.ask(address, asked);
  }));
  await page.save('plate', { minimum: 5 }, [table('alleles.tsv', 'alleles of 5', 1)]);
  await assert.rejects(page.save('plate', { minimum: 10 }, [table('alleles.tsv', 'alleles of 10', 2)]), /does not answer/);
  const before = await keptOf(new ServedFolder('workdir/', server.ask), 'plate');
  assert.deepEqual([before.about.minimum, await textsOf(before)], [5, { 'alleles.tsv': 'alleles of 5' }]);
  await late();
  const after = await keptOf(new ServedFolder('workdir/', server.ask), 'plate');
  assert.deepEqual([after.about.minimum, await textsOf(after), after.missing], [10, { 'alleles.tsv': 'alleles of 10' }, []]);
  // The page takes it for its own.
  await page.save('plate', { minimum: 11 }, [table('alleles.tsv', 'alleles of 10', 2)]);
  assert.equal((await keptOf(new ServedFolder('workdir/', server.ask), 'plate')).about.minimum, 11);
});

test('a server of an earlier version, which gives no tags, keeps analyses as well', async () => {
  const server = folderServer({ compares: false });
  const files = gate();
  const a = new Kept(new ServedFolder('workdir/', async (address, asked) => {
    if (asked?.method === 'PUT' && address.endsWith('/genotypes.tsv')) await files.pass();
    return server.ask(address, asked);
  }));
  const b = new Kept(new ServedFolder('workdir/', server.ask));
  await b.save('plate', { minimum: 5 }, [table('alleles.tsv', 'alleles of 5', 1)]);
  await b.save('plate', { minimum: 6 }, [table('alleles.tsv', 'alleles of 6', 2)]);
  await a.open('plate');
  // While one sends its files, the other keeps the analysis: the first finds that before it writes the description.
  const first = a.save('plate', { minimum: 1 }, [table('genotypes.tsv', 'genotypes of 1', 3)]).then(() => null, (error) => error);
  await until(() => files.reached);
  await b.save('plate', { minimum: 99 }, [table('alleles.tsv', 'alleles of 99', 3)]);
  files.open();
  assert.ok((await first) instanceof ChangedElsewhere);
  const found = await keptOf(new ServedFolder('workdir/', server.ask), 'plate');
  assert.deepEqual([found.about.minimum, await textsOf(found), found.missing], [99, { 'alleles.tsv': 'alleles of 99' }, []]);
});

test('a file that is not the one that was kept is named and not opened', async () => {
  const folder = new MemoryFolder();
  await new Kept(folder).save('plate', {}, [table('alleles.tsv', 'alleles of 5', 1), table('genotypes.tsv', 'genotypes of 5', 2)]);
  await (await (await folder.folder('plate')).folder('files')).write('alleles.tsv', new Blob(['written by something else']));
  const page = new Kept(folder);
  const found = await page.open('plate');
  assert.deepEqual([found.files.map((file) => file.path), found.missing.map((file) => [file.path, file.why])], [['genotypes.tsv'], [['alleles.tsv', 'other']]]);
  assert.deepEqual(whyNotKept({ missing: found.missing }), [
    'Not the file that was kept: alleles.tsv (12 B). The file of this name has another size, so it was written by something else or not to the end. Add it again, or run the step that wrote it.',
  ]);
  // Written once more by its step, it is kept as any other, though the numbers of the files are the same.
  await page.save('plate', {}, [table('genotypes.tsv', 'genotypes of 5', 2), table('alleles.tsv', 'alleles of 5', 1)]);
  assert.deepEqual(await textsOf(await keptOf(folder, 'plate')), { 'alleles.tsv': 'alleles of 5', 'genotypes.tsv': 'genotypes of 5' });
});

test('an analysis that was kept before its files had versions is opened and kept on', async () => {
  const folder = new MemoryFolder();
  const analysis = await folder.folder('plate');
  const files = await analysis.folder('files');
  await files.write('alleles.tsv', new Blob(['alleles of 5']));
  await (await files.folder('out')).write('genotypes.tsv', new Blob(['genotypes of 5']));
  // The description as the releases before wrote it: no file says which folder it is in.
  const described = (path, size, added) => ({ path, from: 'alleles', added, size, copied: true });
  await analysis.write('analysis.json', new Blob([JSON.stringify({ name: 'plate7', minimum: 5, updated: 1, revision: '1-abc', files: [described('alleles.tsv', 12, 1), described('out/genotypes.tsv', 14, 2)] })]));
  const page = new Kept(folder);
  const found = await page.open('plate');
  assert.deepEqual([await textsOf(found), found.missing], [{ 'alleles.tsv': 'alleles of 5', 'out/genotypes.tsv': 'genotypes of 5' }, []]);
  await page.save('plate', { minimum: 10 }, [{ ...found.files[0], copied: true }, table('out/genotypes.tsv', 'genotypes of 10', 3)]);
  // The file that did not change stays where it is; the one that was replaced is gone from there.
  assert.deepEqual(await files.names(), ['alleles.tsv', 'out']);
  assert.deepEqual(await (await files.folder('out')).names(), []);
  assert.deepEqual(await textsOf(await keptOf(folder, 'plate')), { 'alleles.tsv': 'alleles of 5', 'out/genotypes.tsv': 'genotypes of 10' });
});

test('an analysis whose description was written without an answer is kept on, and what broken saves left behind is removed later', async () => {
  const folder = new MemoryFolder();
  let answers = true;
  const lost = () => { if (!answers) throw new Error('the server of this page does not answer'); };
  let time = 1e12;
  const page = new Kept(new Watched(folder, { read: lost, written: (name) => { if (name === 'analysis.json' && time === 1e12 + 1) { answers = false; lost(); } } }), () => time);
  await page.save('plate', { minimum: 5 }, [table('alleles.tsv', 'alleles of 5', 1)]);
  time += 1;
  await assert.rejects(page.save('plate', { minimum: 10 }, [table('alleles.tsv', 'alleles of 10', 2)]), /does not answer/);
  // It was written all the same: the next save takes it for its own, not for that of another browser.
  answers = true;
  assert.equal((await keptOf(folder, 'plate')).about.minimum, 10);
  const analysis = await folder.folder('plate');
  await (await analysis.folder('files-999999999999-abandoned')).write('alleles.tsv', new Blob(['of a tab that was closed']));
  time += 1;
  await page.save('plate', { minimum: 11 }, [table('alleles.tsv', 'alleles of 11', 3)]);
  assert.equal((await keptOf(folder, 'plate')).about.minimum, 11);
  // Another browser may still be sending the files of a folder that no description names, unless it is old.
  assert.ok((await analysis.names()).includes('files-999999999999-abandoned'));
  time += 25 * 60 * 60 * 1000;
  await page.save('plate', { minimum: 12 }, [table('alleles.tsv', 'alleles of 11', 3)]);
  const found = await keptOf(folder, 'plate');
  assert.deepEqual((await analysis.names()).sort(), ['analysis.json', 'files', found.about.files[0].folder]);
  assert.deepEqual(await textsOf(found), { 'alleles.tsv': 'alleles of 11' });
});
