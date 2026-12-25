// Files added to the analysis on the page: chosen, dropped on the page,
// or the example plate. Each function takes the state of the page
// (state.js); the analysis that takes the files is the one that was on
// the page when they were asked for.

import { byId } from './dom.js';
import { latest, ofPage } from './latest.js';

export const EXAMPLE = ['plate.fastq.gz', 'indices.tsv'];

/** Ask for files from this computer; resolves with their names. */
export function chooseFiles({ analysis }) {
  const input = byId('file-input');
  return new Promise((resolve) => {
    input.value = '';
    input.onchange = () => resolve(analysis.addFiles(input.files));
    input.oncancel = () => resolve([]);
    input.click();
  });
}

/**
 * Add the example plate, which comes from the server of the page; the
 * page waits for it. `view` draws the page (view.js), and
 * `stillCurrent()` says whether the server still has the version of the
 * page of this tab (current.js): the example of another is not taken.
 */
export async function loadExample({ page, view, current }) {
  if (page.loading !== null) return;
  const loaded = page.whileLoading('Loading the example plate', async (signal) => {
    if (!(await current.check())) return null;
    return Promise.all(EXAMPLE.map(async (name) => {
      const answer = await latest(ofPage(`example/${name}`), signal);
      if (!answer.ok) throw new Error(`example/${name}: ${answer.status}`);
      return new File([await answer.blob()], name);
    }));
  });
  view.loading();
  try {
    page.analysis.addFiles((await loaded) ?? [], 'example');
  } finally {
    view.loading();
  }
}

/** Take the files that are dropped anywhere on the page. While the page waits for something, none are: the analysis they are meant for is not there yet. */
export function watchDrops(page) {
  const veil = byId('drop-veil');
  let depth = 0;
  const withFiles = (event) => [...(event.dataTransfer?.types ?? [])].includes('Files');
  window.addEventListener('dragenter', (event) => {
    if (!withFiles(event)) return;
    depth += 1;
    veil.hidden = page.loading !== null;
  });
  window.addEventListener('dragleave', (event) => {
    if (!withFiles(event)) return;
    depth = Math.max(0, depth - 1);
    if (depth === 0) veil.hidden = true;
  });
  window.addEventListener('dragover', (event) => {
    if (withFiles(event)) event.preventDefault();
  });
  window.addEventListener('drop', (event) => {
    if (!withFiles(event)) return;
    event.preventDefault();
    depth = 0;
    veil.hidden = true;
    if (page.loading === null) page.analysis.addFiles(event.dataTransfer.files);
  });
}
