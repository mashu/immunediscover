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

/**
 * What the box says of an analysis (state.js): whether and where it is
 * kept, or why not. `keptIn` is the folder of the computer that serves
 * the page, or null when the browser keeps the analyses.
 */
export function analysisStatus(analysis, keptIn) {
  const where = keptIn ? `in ${keptIn}, on the computer that serves this page` : 'on this computer';
  const notKept = analysis.notKept?.replace(/\.$/, '');
  if (analysis.changedElsewhere === 'changed') return `Not kept: ${notKept}. Keep what is on this page as a new analysis, or open the kept one again.`;
  if (analysis.changedElsewhere === 'deleted') return `Not kept: ${notKept}. Keep what is on this page as a new analysis to have it kept.`;
  if (notKept) return `Not kept: ${notKept}. The next change tries again.`;
  if (analysis.beingKept) return `Being kept ${where}…`;
  if (analysis.id === null) return keptIn ? `Once it has files, the analysis is kept ${where}.` : 'Will be kept on this computer once it has files.';
  return keptIn ? `Kept ${where}. Every browser that opens this page finds it there.` : 'Kept on this computer. It is here again when you come back.';
}

/** What the page is fetching, in a line above everything else, with a button that gives it up; the rest of the page waits. */
export function drawLoading({ page }) {
  const { loading } = page;
  byId('app').inert = loading !== null;
  byId('loading').hidden = loading === null;
  if (loading === null) return;
  fill(byId('loading'),
    h('p', { class: 'working' }, h('i', { 'aria-hidden': 'true' }), `${loading.said}…`),
    h('button', { type: 'button', id: 'give-up', onclick: loading.giveUp }, 'Cancel'));
}

export function drawAnalysis(app) {
  const { page, keeping } = app;
  const { analysis } = page;
  const box = byId('analysis');
  if (!keeping.kept) {
    fill(box);
    box.hidden = true;
    return;
  }
  box.hidden = false;
  const busy = page.busy;
  const files = keeping.filesOf(analysis);
  const { question } = keeping;
  // What the analysis lacks on the page, and what of the page is not kept, each with the reason.
  const lacking = whyNotKept({
    missing: analysis.missing,
    unkept: files.filter((file) => !file.copied),
    served: Boolean(keeping.keptIn),
    addedByHand: ADDED_BY_HAND,
  });
  const remove = h('button', {
    type: 'button', class: 'quiet danger', disabled: busy || analysis.id === null,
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
    h('p', { class: 'help', id: 'analysis-status' }, analysisStatus(analysis, keeping.keptIn)),
    analysis.changedElsewhere ? h('div', { class: 'analysis-actions' },
      h('button', { type: 'button', id: 'keep-as-new', disabled: busy, onclick: () => keeping.keepAsNew() }, 'Keep as a new analysis'),
      analysis.changedElsewhere === 'changed' ? h('button', { type: 'button', class: 'quiet', id: 'open-kept', disabled: busy, onclick: () => keeping.openAnalysis(analysis.id) }, 'Open the kept one') : null) : null,
    question ? h('div', { class: 'analysis-question', role: 'alert' },
      h('p', {}, question.said),
      h('div', { class: 'analysis-actions' },
        h('button', { type: 'button', class: 'danger', id: 'go-on-without', disabled: busy, onclick: question.goOn }, 'Go on without it'),
        h('button', { type: 'button', class: 'quiet', id: 'stay', onclick: question.stay }, 'Stay here'))) : null,
    lacking.map((said) => h('p', { class: 'help missing' }, said)),
    keeping.unopened ? h('p', { class: 'help missing' }, keeping.unopened) : null,
    h('div', { class: 'analysis-actions' },
      h('button', { type: 'button', class: 'quiet', id: 'new-analysis', disabled: busy || (analysis.id === null && files.length === 0), onclick: () => keeping.newAnalysis() }, 'New analysis'),
      remove),
    keeping.others.length > 0 ? h('label', { class: 'earlier' }, h('span', {}, 'Open an earlier analysis'),
      h('select', {
        id: 'earlier-analyses', disabled: busy,
        onchange: (event) => { if (event.currentTarget.value) keeping.openAnalysis(event.currentTarget.value); },
      },
      h('option', { value: '' }, `${keeping.others.length} kept`),
      keeping.others.map((entry) => h('option', { value: entry.id }, `${analysisName(entry)} · ${dayOf(entry.updated)} · ${entry.steps.length} step${entry.steps.length === 1 ? '' : 's'} · ${sizeOf(entry.bytes)}`)))) : null);
}
