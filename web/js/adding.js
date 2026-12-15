// Files added to the page: chosen, dropped on it, or the example plate.

import { byId } from './dom.js';
import { latest } from './latest.js';
import { app } from './state.js';

export const EXAMPLE = ['plate.fastq.gz', 'indices.tsv'];

export function addFiles(list, from = 'you') {
  const paths = [];
  for (const file of list) {
    app.files.all.set(file.name, { blob: file, from, added: ++app.files.count });
    paths.push(file.name);
  }
  if (paths.length > 0) app.files.changed();
  return paths;
}

/** Ask for files from this computer; resolves with their names. */
export function chooseFiles() {
  const input = byId('file-input');
  return new Promise((resolve) => {
    input.value = '';
    input.onchange = () => resolve(addFiles(input.files));
    input.oncancel = () => resolve([]);
    input.click();
  });
}

export async function loadExample() {
  const button = byId('load-example');
  button.disabled = true;
  try {
    const files = await Promise.all(EXAMPLE.map(async (name) => {
      const answer = await latest(`example/${name}`);
      if (!answer.ok) throw new Error(`example/${name}: ${answer.status}`);
      return new File([await answer.blob()], name);
    }));
    addFiles(files, 'example');
  } finally {
    button.disabled = false;
  }
}

export function watchDrops() {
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
    addFiles(event.dataTransfer.files);
  });
}
