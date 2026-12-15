// The analysis on the page and the others that are kept: begin a new
// one, open another, delete this one. Every function takes the parts of
// the page (`app` in main.js); what the box says of the analysis is
// worked out apart from the drawing (`analysisStatus`).

import { byId, fill, h } from './dom.js';
import { ADDED_BY_HAND } from './keeping.js';
import { whyNotKept } from './kept.js';
import { sizeOf } from './tables.js';

const dayOf = (time) => new Date(time).toLocaleDateString(undefined, { year: 'numeric', month: 'short', day: 'numeric' });

/** What an analysis is called in the list: the name of its plate, or the day it was begun. */
export const analysisName = (entry) => entry.name || `Analysis of ${dayOf(entry.created ?? entry.updated)}`;

/** Where analyses are kept, in words: in the browser of this computer, or in a folder of the computer that serves the page. */
const whereOf = (keeping) => (keeping.keptIn ? `in ${keeping.keptIn}, on the computer that serves this page` : 'on this computer');

/** What the box says of the analysis on the page (`keeping` is keeping.js): whether and where it is kept, or why not. */
export function analysisStatus(keeping) {
  const where = whereOf(keeping);
  const notKept = keeping.notKept?.replace(/\.$/, '');
  if (keeping.changedElsewhere === 'changed') return `Not kept: ${notKept}. Keep what is on this page as a new analysis, or open the kept one again.`;
  if (keeping.changedElsewhere === 'deleted') return `Not kept: ${notKept}. Keep what is on this page as a new analysis to have it kept.`;
  if (keeping.notKept) return `Not kept: ${notKept}. The next change tries again.`;
  if (keeping.keeping) return `Being kept ${where}…`;
  if (!keeping.analysis) return keeping.keptIn ? `Once it has files, the analysis is kept ${where}.` : 'Will be kept on this computer once it has files.';
  return keeping.keptIn ? `Kept ${where}. Every browser that opens this page finds it there.` : 'Kept on this computer. It is here again when you come back.';
}

export function drawAnalysis(app) {
  const { page, keeping } = app;
  const box = byId('analysis');
  if (!keeping.kept) {
    fill(box);
    box.hidden = true;
    return;
  }
  box.hidden = false;
  const busy = page.busy;
  const files = keeping.analysisNow().files;
  // What the analysis lacks on the page, and what of the page is not kept, each with the reason.
  const lacking = whyNotKept({
    missing: keeping.analysis?.missing ?? [],
    unkept: files.filter((file) => !file.copied),
    served: Boolean(keeping.keptIn),
    addedByHand: ADDED_BY_HAND,
  });
  const remove = h('button', {
    type: 'button', class: 'quiet danger', disabled: busy || !keeping.analysis,
    onclick: (event) => {
      // Asked twice: what is deleted is gone.
      if (event.currentTarget.dataset.sure === 'yes') keeping.deleteAnalysis();
      else {
        event.currentTarget.dataset.sure = 'yes';
        event.currentTarget.textContent = 'Delete it for good?';
      }
    },
  }, 'Delete this analysis');
  fill(box,
    h('h2', {}, 'Analysis'),
    h('p', { class: 'help', id: 'analysis-status' }, analysisStatus(keeping)),
    keeping.changedElsewhere ? h('div', { class: 'analysis-actions' },
      h('button', { type: 'button', id: 'keep-as-new', disabled: busy, onclick: () => keeping.keepAsNew() }, 'Keep as a new analysis'),
      keeping.changedElsewhere === 'changed' ? h('button', { type: 'button', class: 'quiet', id: 'open-kept', disabled: busy, onclick: () => keeping.openAnalysis(keeping.analysis.id) }, 'Open the kept one') : null) : null,
    lacking.map((said) => h('p', { class: 'help missing' }, said)),
    keeping.unopened ? h('p', { class: 'help missing' }, keeping.unopened) : null,
    h('div', { class: 'analysis-actions' },
      h('button', { type: 'button', class: 'quiet', id: 'new-analysis', disabled: busy || (!keeping.analysis && files.length === 0), onclick: () => keeping.newAnalysis() }, 'New analysis'),
      remove),
    keeping.others.length > 0 ? h('label', { class: 'earlier' }, h('span', {}, 'Open an earlier analysis'),
      h('select', {
        id: 'earlier-analyses', disabled: busy,
        onchange: (event) => { if (event.currentTarget.value) keeping.openAnalysis(event.currentTarget.value); },
      },
      h('option', { value: '' }, `${keeping.others.length} kept`),
      keeping.others.map((entry) => h('option', { value: entry.id }, `${analysisName(entry)} · ${dayOf(entry.updated)} · ${entry.steps.length} step${entry.steps.length === 1 ? '' : 's'} · ${sizeOf(entry.bytes)}`)))) : null);
}
