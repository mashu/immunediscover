// Whether a tab is still the page its server has (current.js): the
// version a page names, the comparison with the page on the server, and
// that a tab of an earlier version starts no step. Needs no program.
//
//   node --test web/test/*.test.mjs

import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import { test } from 'node:test';

import { Current, OUTDATED, PATIENCE, compare, versionIn } from '../js/current.js';
import { PageState } from '../js/state.js';
import { Workflow } from '../js/workflow.js';
import { viewStub } from './node-engine.mjs';

/** A page as `scripts/web-app.sh copy` and `immunediscover serve` write it: the note at the end of the head. */
const pageOf = (version, more = '') => `<!doctype html>\n<html><head>\n  <meta charset="utf-8">\n${more}  <meta name="immunediscover-page" content="${version}">\n</head><body></body></html>\n`;

/** What `fetch` resolves to. */
const answered = (body, status = 200) => ({ ok: status >= 200 && status < 300, status, text: async () => body });

test('a page names its version in a note, and only there', () => {
  assert.equal(versionIn(pageOf('page-0a1b2c3d')), 'page-0a1b2c3d');
  // As `serve` writes it, with the note of the folder after it.
  assert.equal(versionIn(pageOf('0123456789abcdef-fedcba9876543210', '<meta name="immunediscover-workdir" content="/data/plates">\n')), '0123456789abcdef-fedcba9876543210');
  assert.equal(versionIn('<meta name="immunediscover-workdir" content="/data">'), null);
  assert.equal(versionIn('<p>immunediscover-page</p>'), null);
  assert.equal(versionIn(''), null);
});

test('web/ as it is names no version: its tabs are never told to reload', async () => {
  const source = await readFile(new URL('../index.html', import.meta.url), 'utf8');
  assert.equal(versionIn(source), null);
  // The notice and its button are on the page, hidden until needed.
  for (const id of ['outdated', 'outdated-text', 'reload']) assert.match(source, new RegExp(`id="${id}"`));
  assert.match(source, /<div class="outdated" id="outdated" role="alert" hidden>/);
});

test('the server is asked afresh, and its page compared with the version of the tab', async () => {
  const asked = [];
  const server = (body, status) => async (signal) => {
    asked.push(signal);
    return answered(body, status);
  };
  assert.equal(await compare('page-1', server(pageOf('page-1'))), 'same');
  assert.equal(await compare('page-1', server(pageOf('page-2'))), 'other');
  assert.equal(asked.length, 2);
  assert.ok(asked.every((signal) => signal instanceof AbortSignal && !signal.aborted));
});

test('what cannot be told counts as the same version: the check never holds up work', async () => {
  const never = async () => { throw new Error('asked although the tab names no version'); };
  // A tab without a version (web/ as it is) does not ask.
  assert.equal(await compare(null, never), 'unknown');
  // Offline, refused, an answer that is not the page, a page without the note.
  assert.equal(await compare('page-1', async () => { throw new TypeError('Failed to fetch'); }), 'unknown');
  assert.equal(await compare('page-1', async () => answered('Not Found', 404)), 'unknown');
  assert.equal(await compare('page-1', async () => answered('<html><head></head></html>')), 'unknown');
  assert.equal(await compare('page-1', async () => ({ ok: true, text: async () => { throw new Error('cut off'); } })), 'unknown');
  // A server that does not answer is given up after the patience.
  const silent = (signal) => new Promise((resolve, reject) => {
    signal.addEventListener('abort', () => reject(new DOMException('aborted', 'AbortError')));
  });
  const started = Date.now();
  assert.equal(await compare('page-1', silent, 30), 'unknown');
  assert.ok(Date.now() - started < 1000);
  assert.ok(PATIENCE <= 5000, 'a step waits at most a few seconds for the check');
});

test('a tab of an earlier version says so once, and from then on starts nothing', async () => {
  let version = 'page-1';
  let asked = 0;
  let told = 0;
  const current = new Current({
    own: 'page-1',
    ask: async () => {
      asked += 1;
      return answered(pageOf(version));
    },
    outdated: () => { told += 1; },
  });
  assert.equal(await current.check(), true);
  assert.equal(current.behind, false);
  version = 'page-2';
  assert.equal(await current.check(), false);
  assert.equal(await current.check(), false);
  assert.deepEqual({ asked, told, behind: current.behind }, { asked: 2, told: 1, behind: true });
  // Even if the server had the version of the tab again: what it fetched since may be of the other.
  version = 'page-1';
  assert.equal(await current.check(), false);
  assert.match(OUTDATED, /earlier version of immunediscover/);
  assert.match(OUTDATED, /Reload the tab; your analysis is kept\./);
});

test('a step of a tab of an earlier version is not started', async () => {
  const page = new PageState();
  const view = viewStub(page);
  const engine = { run: () => { throw new Error('the program was started'); }, running: null };
  const { analysis } = page;
  const keeping = { keepWaiting() {}, keepSoon() {} };
  const current = { check: async () => false };
  const workflow = new Workflow(page, engine, view, keeping, current);
  assert.equal(await workflow.run('exact'), false);
  // Its state is not touched: not marked as running, failed or out of date.
  assert.equal(analysis.runs.has('exact'), false);
  assert.equal(page.busy, false);
  // Nor the ticked steps.
  analysis.series.tick('exact', true);
  await workflow.runSeries();
  assert.deepEqual(analysis.series.outcome, { kind: 'outdated', step: 'exact' });
  assert.equal(analysis.series.running, false);
  assert.equal(analysis.runs.has('exact'), false);
  // The page showed that it asked its server, and nothing else.
  assert.deepEqual([...new Set(view.drawn.map((drawn) => drawn.part))], ['all']);
  assert.equal(view.drawn.at(-1).running, null);
});
