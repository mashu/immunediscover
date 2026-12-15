// The page: the steps on the left, the form of the current step, the
// plate beside it and the results below. This module wires the parts
// together and starts the page.

import { chooseFiles, loadExample, watchDrops } from './adding.js';
import { FROM_DATABASE, FROM_GENOMES, genomeFiles, loadBuiltIn } from './database.js';
import { byId, h, rich, tip } from './dom.js';
import { Engine } from './engine.js';
import { explained } from './explain.js';
import { listOthers, openAnalysis } from './keeping.js';
import { Kept, LARGEST_SERVED, rememberedAnalysis, servedFolder, storedFolder } from './kept.js';
import { latest } from './latest.js';
import { drawFiles, drawPlateName } from './railview.js';
import { drawPlate } from './benchview.js';
import { COMMANDS, app } from './state.js';
import { beginWhereTheFilesAre, rebuildPlate, suggestInputs } from './steps.js';
import { sizeOf } from './tables.js';
import { drawAll, drawThreads, show } from './view.js';
import { learnUsualValues } from './workflow.js';

app.engine = new Engine({ single: 'bin/immunediscover.wasm', threaded: 'bin/immunediscover-threads.wasm' });

async function start() {
  try {
    app.spec = await app.engine.describe();
  } catch (error) {
    byId('starting').classList.add('failed');
    byId('starting-text').textContent = `The program could not be loaded: ${error.message}. Reload the page; if that does not help, the browser may be too old to run it.`;
    return;
  }
  byId('version').textContent = app.spec.version;
  await drawThreads();
  tip.on(byId('threads'), () => [h('strong', {}, app.threads.title), h('span', {}, rich(app.threads.text))]);
  explained(byId('local'), 'The program itself was loaded into this page and runs on your computer. Files you add are opened by your browser and are not sent to a server. What the steps write is kept in the storage of this browser on this computer, so that the analysis is here again on the next visit; "Delete this analysis" removes it from there. Download what you want to keep elsewhere.');
  await learnUsualValues();
  app.files.addEventListener('change', async () => {
    suggestInputs();
    beginWhereTheFilesAre();
    await rebuildPlate();
    drawAll();
  });
  byId('add-files').addEventListener('click', () => chooseFiles());
  byId('find-file').addEventListener('input', drawFiles);
  byId('load-example').addEventListener('click', loadExample);
  byId('all-commands').addEventListener('click', () => show(COMMANDS));
  drawPlateName();
  window.matchMedia('(prefers-color-scheme: dark)').addEventListener('change', drawPlate);
  document.addEventListener('keydown', (event) => {
    if (event.key === 'Escape' && app.plate.selected) {
      app.plate.selected = null;
      drawPlate();
    }
  });
  watchDrops();
  // The alleles that come with the page, for the steps that are given none.
  app.builtIn = await loadBuiltIn(latest);
  for (const { path, blob } of app.builtIn?.files ?? []) app.files.all.set(path, { blob, from: FROM_DATABASE, added: ++app.files.count });
  for (const { path, blob } of genomeFiles()) app.files.all.set(path, { blob, from: FROM_GENOMES, added: ++app.files.count });
  suggestInputs();
  // Analyses are kept in the folder of the server of this page when it has one, else in this browser.
  const served = servedFolder();
  const folder = served?.folder ?? await storedFolder();
  app.kept = folder ? new Kept(folder) : null;
  app.keptIn = served?.shown ?? null;
  if (app.keptIn) {
    // The note in the header says where files go.
    // The note in the header says where files go, and its colour that they leave this computer.
    byId('local').classList.add('away');
    [...byId('local').childNodes].filter((node) => node.nodeType === Node.TEXT_NODE && node.textContent.trim()).forEach((node) => { node.textContent = ' Your files are kept on the server of this page '; });
    explained(byId('local'), `The program itself was loaded into this page and runs on your computer. The files you add and what the steps write are sent to the computer that serves this page and kept there in the folder ${app.keptIn}, each file up to ${sizeOf(LARGEST_SERVED)}. Everyone who opens this page finds the analyses there and can open or delete them. Nothing is sent anywhere else.`);
  }
  await listOthers();
  byId('starting').hidden = true;
  byId('app').hidden = false;
  // The analysis that was worked on last is on the page again. A folder
  // of the server holds the analyses of everyone: there it is the one
  // this browser worked on last.
  const last = app.keptIn ? app.others.find((entry) => entry.id === rememberedAnalysis()) : app.others[0];
  if (!last || !(await openAnalysis(last.id))) drawAll();
}

// For the tests in a browser: what the page knows.
window.immunediscover = app;
start();
