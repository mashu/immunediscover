// Files added to the page: chosen, dropped on it, or the example plate.
// Each function takes the state of the page (state.js) to add them to.

import { byId } from './dom.js';
import { latest, ofPage } from './latest.js';

export const EXAMPLE = ['plate.fastq.gz', 'indices.tsv'];

/** Ask for files from this computer; resolves with their names. */
export function chooseFiles(page) {
  const input = byId('file-input');
  return new Promise((resolve) => {
    input.value = '';
    input.onchange = () => resolve(page.addFiles(input.files));
    input.oncancel = () => resolve([]);
    input.click();
  });
}

/**
 * Add the example plate, which comes from the server of the page.
 * `stillCurrent()` says whether the server still has the version of the
 * page of this tab (current.js): the example of another is not taken.
 */
export async function loadExample(page, stillCurrent = async () => true) {
  const button = byId('load-example');
  button.disabled = true;
  try {
    if (!(await stillCurrent())) return;
    const files = await Promise.all(EXAMPLE.map(async (name) => {
      const answer = await latest(ofPage(`example/${name}`));
      if (!answer.ok) throw new Error(`example/${name}: ${answer.status}`);
      return new File([await answer.blob()], name);
    }));
    page.addFiles(files, 'example');
  } finally {
    button.disabled = false;
  }
}

export function watchDrops(page) {
  const veil = byId('drop-veil');
  let depth = 0;
  const withFiles = (event) => [...(event.dataTransfer?.types ?? [])].includes('Files');
  window.addEventListener('dragenter', (event) => {
    if (!withFiles(event)) return;
    depth += 1;
    veil.hidden = false;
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
    page.addFiles(event.dataTransfer.files);
  });
}
