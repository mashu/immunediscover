// The analysis on the page and the others that are kept.

import { byId, fill, h } from './dom.js';
import { ADDED_BY_HAND, analysisNow, deleteAnalysis, keepAsNew, newAnalysis, openAnalysis } from './keeping.js';
import { whyNotKept } from './kept.js';
import { app } from './state.js';
import { sizeOf } from './tables.js';

export const dayOf = (time) => new Date(time).toLocaleDateString(undefined, { year: 'numeric', month: 'short', day: 'numeric' });

/** What an analysis is called in the list: the name of its plate, or the day it was begun. */
export const analysisName = (entry) => entry.name || `Analysis of ${dayOf(entry.created ?? entry.updated)}`;

/** The analysis on the page and the others that are kept: begin a new one, open another, delete this one. */
export function drawAnalysis() {
  const box = byId('analysis');
  if (!app.kept) {
    fill(box);
    box.hidden = true;
    return;
  }
  box.hidden = false;
  const busy = Boolean(app.running);
  // What the analysis lacks on the page, and what of the page is not kept, each with the reason.
  const lacking = whyNotKept({
    missing: app.analysis?.missing ?? [],
    unkept: analysisNow().files.filter((file) => !file.copied),
    served: Boolean(app.keptIn),
    addedByHand: ADDED_BY_HAND,
  });
  // In the browser of this computer, or in a folder of the computer that serves the page.
  const where = app.keptIn ? `in ${app.keptIn}, on the computer that serves this page` : 'on this computer';
  const status = app.changedElsewhere === 'changed' ? `Not kept: ${app.notKept.replace(/\.$/, '')}. Keep what is on this page as a new analysis, or open the kept one again.`
    : app.changedElsewhere === 'deleted' ? `Not kept: ${app.notKept.replace(/\.$/, '')}. Keep what is on this page as a new analysis to have it kept.`
    : app.notKept ? `Not kept: ${app.notKept.replace(/\.$/, '')}. The next change tries again.`
    : app.keeping ? `Being kept ${where}…`
      : !app.analysis ? (app.keptIn ? `Once it has files, the analysis is kept ${where}.` : 'Will be kept on this computer once it has files.')
        : app.keptIn ? `Kept ${where}. Every browser that opens this page finds it there.`
          : 'Kept on this computer. It is here again when you come back.';
  const remove = h('button', {
    type: 'button', class: 'quiet danger', disabled: busy || !app.analysis,
    onclick: (event) => {
      // Asked twice: what is deleted is gone.
      if (event.currentTarget.dataset.sure === 'yes') deleteAnalysis();
      else {
        event.currentTarget.dataset.sure = 'yes';
        event.currentTarget.textContent = 'Delete it for good?';
      }
    },
  }, 'Delete this analysis');
  fill(box,
    h('h2', {}, 'Analysis'),
    h('p', { class: 'help', id: 'analysis-status' }, status),
    app.changedElsewhere ? h('div', { class: 'analysis-actions' },
      h('button', { type: 'button', id: 'keep-as-new', disabled: busy, onclick: keepAsNew }, 'Keep as a new analysis'),
      app.changedElsewhere === 'changed' ? h('button', { type: 'button', class: 'quiet', id: 'open-kept', disabled: busy, onclick: () => openAnalysis(app.analysis.id) }, 'Open the kept one') : null) : null,
    lacking.map((said) => h('p', { class: 'help missing' }, said)),
    app.unopened ? h('p', { class: 'help missing' }, app.unopened) : null,
    h('div', { class: 'analysis-actions' },
      h('button', { type: 'button', class: 'quiet', id: 'new-analysis', disabled: busy || (!app.analysis && analysisNow().files.length === 0), onclick: newAnalysis }, 'New analysis'),
      remove),
    app.others.length > 0 ? h('label', { class: 'earlier' }, h('span', {}, 'Open an earlier analysis'),
      h('select', {
        id: 'earlier-analyses', disabled: busy,
        onchange: (event) => { if (event.currentTarget.value) openAnalysis(event.currentTarget.value); },
      },
      h('option', { value: '' }, `${app.others.length} kept`),
      app.others.map((entry) => h('option', { value: entry.id }, `${analysisName(entry)} · ${dayOf(entry.updated)} · ${entry.steps.length} step${entry.steps.length === 1 ? '' : 's'} · ${sizeOf(entry.bytes)}`)))) : null);
}
