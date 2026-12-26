// The page: the steps on the left, the form of the current step, the
// plate beside it and the results below. This module makes the parts
// and wires them together, then starts the page:
//
//   page      the state of the page (state.js)
//   engine    the program, run in workers (engine.js)
//   workflow  running steps and the ticked steps in a row (workflow.js)
//   keeping   the analyses kept between visits (keeping.js)
//   current   whether the server still has the version of this tab (current.js)
//   view      what draws the page (view.js)

import { chooseFiles, loadExample, watchDrops } from './adding.js';
import { Current, NOTE, OUTDATED } from './current.js';
import { genomeFiles, loadBuiltIn } from './database.js';
import { byId, fill, h, rich, tip } from './dom.js';
import { Engine } from './engine.js';
import { explained } from './explain.js';
import { FROM_DATABASE, FROM_GENOMES } from './files.js';
import { Keeping } from './keeping.js';
import { LARGEST_SERVED, rememberedAnalysis, servedFolder, storedFolder } from './kept.js';
import { latest, ofPage } from './latest.js';
import { COMMANDS, PageState } from './state.js';
import { beginWhereTheFilesAre, rebuildPlate, suggestInputs } from './steps.js';
import { sizeOf } from './tables.js';
import { viewOf } from './view.js';
import { Workflow } from './workflow.js';

const page = new PageState();
const engine = new Engine({ single: ofPage('bin/immunediscover.wasm'), threaded: ofPage('bin/immunediscover-threads.wasm') });
const view = {};
const keeping = new Keeping(page, view);
// The page as its server has it now: at the address of this tab, asked afresh.
const pageAddress = window.location.href.split('#')[0];
const current = new Current({
  own: document.querySelector(`meta[name="${NOTE}"]`)?.content || null,
  ask: (signal) => fetch(pageAddress, { cache: 'no-cache', signal }),
  outdated: () => {
    byId('outdated-text').textContent = OUTDATED;
    byId('outdated').hidden = false;
  },
});
const workflow = new Workflow(page, engine, view, keeping, current);
const app = { page, engine, workflow, keeping, current, view };
Object.assign(view, viewOf(app));

async function start() {
  try {
    page.spec = await engine.describe();
  } catch (error) {
    byId('starting').classList.add('failed');
    byId('starting-text').textContent = `The program could not be loaded: ${error.message}. Reload the page; if that does not help, the browser may be too old to run it.`;
    return;
  }
  byId('version').textContent = page.spec.version;
  await view.threads();
  tip.on(byId('threads'), () => [h('strong', {}, view.threadsNote.title), h('span', {}, rich(view.threadsNote.text))]);
  explained(byId('local'), 'The program itself was loaded into this page and runs on your computer. Files you add are opened by your browser and are not sent to a server. What the steps write is kept in the storage of this browser on this computer, so that the analysis is here again on the next visit; "Delete this analysis" removes it from there. Download what you want to keep elsewhere.');
  await workflow.learnUsualValues();
  page.addEventListener('change', async () => {
    const { analysis } = page;
    suggestInputs(analysis);
    beginWhereTheFilesAre(analysis);
    await rebuildPlate(analysis);
    view.all();
  });
  // The results of the analysis before are gone at once: those of the next one are drawn when its tables are read.
  page.addEventListener('analysis', () => fill(byId('results')));
  byId('add-files').addEventListener('click', () => chooseFiles(page));
  byId('find-file').addEventListener('input', view.files);
  byId('load-example').addEventListener('click', () => loadExample(app));
  byId('reload').addEventListener('click', () => window.location.reload());
  // A tab that comes back into view finds out at once whether the page was updated meanwhile.
  document.addEventListener('visibilitychange', () => {
    if (document.visibilityState === 'visible') current.check();
  });
  byId('all-commands').addEventListener('click', () => view.show(COMMANDS));
  view.plateName();
  window.matchMedia('(prefers-color-scheme: dark)').addEventListener('change', view.plate);
  document.addEventListener('keydown', (event) => {
    const { plate } = page.analysis;
    if (event.key === 'Escape' && plate.selected) {
      plate.selected = null;
      view.plate();
    }
  });
  watchDrops(page);
  // The browser asks before it closes the tab or loads another page here.
  window.addEventListener('beforeunload', (event) => {
    if (keeping.isWaiting || page.analysis.busy) event.preventDefault();
  });
  // The alleles that come with the page, for the steps that are given none.
  page.builtIn = await loadBuiltIn((address) => latest(ofPage(address)));
  page.bring((page.builtIn?.files ?? []).map(({ path, blob }) => ({ path, blob, from: FROM_DATABASE })));
  page.bring(genomeFiles().map(({ path, blob }) => ({ path, blob, from: FROM_GENOMES })));
  suggestInputs(page.analysis);
  // Analyses are kept in the folder of the server of this page when it has one, else in this browser.
  const served = servedFolder();
  keeping.keepIn(served?.folder ?? await storedFolder(), served?.shown);
  if (keeping.keptIn) {
    // The note in the header says where files go, and its colour that they leave this computer.
    byId('local').classList.add('away');
    [...byId('local').childNodes].filter((node) => node.nodeType === Node.TEXT_NODE && node.textContent.trim()).forEach((node) => { node.textContent = ' Your files are kept on the server of this page '; });
    explained(byId('local'), `The program itself was loaded into this page and runs on your computer. The files you add and what the steps write are sent to the computer that serves this page and kept there in the folder ${keeping.keptIn}, each file up to ${sizeOf(LARGEST_SERVED)}. Everyone who opens this page finds the analyses there and can open or delete them. Nothing is sent anywhere else.`);
  }
  await keeping.listOthers();
  byId('starting').hidden = true;
  byId('app').hidden = false;
  // The analysis this browser worked on last is on the page again. A
  // folder of the server holds the analyses of everyone: there no other
  // is opened in its place.
  const last = keeping.others.find((entry) => entry.id === rememberedAnalysis()) ?? (keeping.keptIn ? undefined : keeping.others[0]);
  if (!last || !(await keeping.openAnalysis(last.id))) view.all();
}

// For the tests in a browser: the parts of the page.
window.immunediscover = app;
start();
