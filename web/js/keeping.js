// The analyses kept between visits: keeping the one on the page after
// every change, opening another, beginning a new one and deleting one.
// Where they are kept and how is kept.js; this is what the page does
// with them.
//
// Two marks of its own, each set and taken off by one method: an
// analysis being put on the page or taken off it (`#opening`), during
// which nothing is kept, and the analysis being written (`keeping`).

import { FROM_DATABASE, FROM_GENOMES } from './database.js';
import { nothing } from './excluded.js';
import { ChangedElsewhere, Kept, filesToKeep, isCopied, isSent, newId, rememberAnalysis } from './kept.js';
import { Screen } from './log.js';
import { STEPS } from './pipeline.js';
import { lastDone } from './series.js';
import { COMMANDS, SUMMED_UP } from './state.js';
import { rebuildPlate, showWritten, suggestInputs } from './steps.js';

/** The files of the page that are its own: they come with it and belong to no analysis. */
export const OWN_OF_PAGE = [FROM_DATABASE, FROM_GENOMES];
/** Where files come from that somebody added: these are not copied when they are large. */
export const ADDED_BY_HAND = ['you', 'example'];

/** How long after the last change the analysis is kept. */
const KEEP_AFTER = 400;

/** A run of a step or command as an analysis keeps it. */
function keptRun(state) {
  return {
    values: state.values, picked: [...state.picked], auto: state.auto,
    status: state.status === 'running' ? 'idle' : state.status,
    seconds: state.seconds, error: state.error, wrote: state.wrote, produced: state.produced, said: state.said ?? '',
    excluded: state.excluded, sorted: state.sorted, read: state.read, tooFew: state.tooFew ?? null,
  };
}

/** Put a run that an analysis kept (`keptRun`) back into the state of its step or command; `has(path)` says which files the page holds. */
function restoreRun(state, was, has) {
  Object.assign(state.values, was.values);
  Object.assign(state, {
    picked: new Set(was.picked ?? []), auto: was.auto ?? state.auto,
    status: was.status ?? 'idle', seconds: was.seconds ?? null, error: was.error ?? null, wrote: was.wrote ?? null,
    produced: (was.produced ?? []).filter(has), said: was.said ?? '',
    excluded: { ...nothing(), ...was.excluded }, sorted: was.sorted ?? null, read: was.read ?? null, tooFew: was.tooFew ?? null,
  });
  if (state.said) {
    state.screen = new Screen();
    state.screen.write(state.said);
  }
}

export class Keeping {
  #opening = false;
  #keeping = false;
  #timer = null;

  /** `page` is the state of the page, `view` what draws the page (view.js). */
  constructor(page, view) {
    this.page = page;
    this.view = view;
    /** the analyses kept on this computer (kept.js), or null where the browser cannot keep any */
    this.kept = null;
    /** the folder of the server of this page that the analyses are kept in, as it is shown; null when the browser keeps them */
    this.keptIn = null;
    /**
     * the analysis on the page once it is kept: `{ id, created, missing }`;
     * `missing` are its files that the page does not hold, as kept.js
     * `open` gives them: they stay part of the analysis
     */
    this.analysis = null;
    /** the other analyses that are kept, for the list to open one from */
    this.others = [];
    /** why the analysis could not be kept the last time, or null */
    this.notKept = null;
    /** `'changed'` or `'deleted'` when it was not kept because another tab or browser changed or deleted it since (kept.js `ChangedElsewhere`), else null */
    this.changedElsewhere = null;
    /** why the kept analyses could not be listed or one could not be opened, or null */
    this.unopened = null;
  }

  /** Whether the analysis is being written at the moment. */
  get keeping() {
    return this.#keeping;
  }

  /** Keep the analyses in `folder` (kept.js), shown as `shown` when it is a folder of the server; none without a folder. */
  keepIn(folder, shown) {
    this.kept = folder ? new Kept(folder) : null;
    this.keptIn = shown ?? null;
  }

  /** Do `work`, which puts an analysis on the page or takes it off, with nothing kept until it ends. */
  async #whileOpening(work) {
    this.#opening = true;
    try {
      return await work();
    } finally {
      this.#opening = false;
    }
  }

  /**
   * What of the page makes an analysis: its files, and what was set and
   * run. The work files of the program are not kept (kept.js).
   */
  analysisNow() {
    const { page } = this;
    const files = filesToKeep([...page.files.all].map(([path, file]) => ({ path, blob: file.blob, from: file.from, added: file.added })), {
      own: OWN_OF_PAGE,
      // A folder of the server takes every file up to a size; the browser everything the steps wrote, and of what was added the smaller files.
      copied: (file) => (this.keptIn ? isSent(file) : isCopied(file, ADDED_BY_HAND)),
    });
    const runs = {};
    for (const [key, state] of page.runs) runs[key] = keptRun(state);
    const about = {
      name: page.name,
      created: this.analysis?.created ?? Date.now(),
      steps: STEPS.filter((step) => page.runs.get(step.id)?.status === 'done').map((step) => step.id),
      runs, ticked: [...page.series.chosen], current: page.current, tab: page.tab,
    };
    return { about, files };
  }

  /** Keep the analysis shortly: after the last of several changes, not after each. */
  keepSoon() {
    if (!this.kept || this.#opening || this.page.busy) return;
    clearTimeout(this.#timer);
    this.#timer = setTimeout(() => this.keepNow(), KEEP_AFTER);
  }

  /**
   * Write the analysis of the page where analyses are kept. An empty page
   * is none. What the page does not hold of it stays part of it.
   */
  async keepNow() {
    clearTimeout(this.#timer);
    if (!this.kept || this.#opening) return;
    const { page } = this;
    const { about, files } = this.analysisNow();
    if (!this.analysis && files.length === 0) return;
    if (!this.analysis) this.analysis = { id: newId(), created: about.created, missing: [] };
    const id = this.analysis.id;
    this.analysis.missing = this.analysis.missing.filter((file) => !page.files.has(file.path));
    this.#keeping = true;
    try {
      this.view.analysis();
      try {
        await this.kept.save(id, about, files, this.analysis.missing);
        Object.assign(this, { notKept: null, changedElsewhere: null });
        rememberAnalysis(id);
      } catch (error) {
        console.warn('The analysis could not be kept:', error);
        this.notKept = error?.message || 'it could not be written';
        this.changedElsewhere = error instanceof ChangedElsewhere ? (error.deleted ? 'deleted' : 'changed') : null;
      }
    } finally {
      this.#keeping = false;
    }
    this.view.analysis();
  }

  /** The files a run removed are no longer part of the analysis, where the page did not hold them. */
  forgetRemoved(paths) {
    if (this.analysis) this.analysis.missing = this.analysis.missing.filter((file) => !paths.includes(file.path));
  }

  /**
   * Keep what is on the page as a new analysis, beside the one that was
   * changed elsewhere. Of the files the page does not hold, those that
   * were never copied stay named.
   */
  async keepAsNew() {
    if (!this.kept || this.page.busy || !this.analysis) return;
    this.analysis = { id: newId(), created: Date.now(), missing: this.analysis.missing.filter((file) => !file.copied) };
    Object.assign(this, { notKept: null, changedElsewhere: null });
    await this.keepNow();
    await this.listOthers();
    this.view.analysis();
  }

  /** Take everything of an analysis off the page: what the page brings stays. */
  clear() {
    this.page.clear(OWN_OF_PAGE);
    Object.assign(this, { analysis: null, notKept: null, changedElsewhere: null });
  }

  /** The other analyses that are kept, the one worked on last first. */
  async listOthers() {
    this.unopened = null;
    try {
      this.others = this.kept ? (await this.kept.list()).filter((entry) => entry.id !== this.analysis?.id) : [];
    } catch (error) {
      this.others = [];
      this.unopened = `The kept analyses could not be listed: ${error?.message || error}.`;
    }
  }

  /** After an analysis was put on the page or taken off: the list of the others, the inputs, the plate and every part of the page. */
  async #shown() {
    await this.listOthers();
    suggestInputs(this.page);
    await rebuildPlate(this.page);
    this.view.plateName();
    this.view.all();
  }

  /** Begin a new analysis: the one on the page is kept first. */
  async newAnalysis() {
    if (this.page.busy) return;
    await this.keepNow();
    this.clear();
    rememberAnalysis(null);
    await this.#shown();
  }

  /** Put an analysis that was kept back on the page; the one on the page is kept first. */
  async openAnalysis(id) {
    const { page } = this;
    if (page.busy) return false;
    await this.keepNow();
    let found = null;
    try {
      found = await this.kept.open(id);
    } catch (error) {
      this.unopened = `The analysis could not be opened: ${error?.message || error}.`;
      this.view.analysis();
      return false;
    }
    if (!found) return false;
    await this.#whileOpening(() => this.#restore(id, found));
    await this.#shown();
    return true;
  }

  /** Put what `open` found of the analysis `id` on the page. */
  #restore(id, found) {
    const { page } = this;
    this.clear();
    const { about } = found;
    this.analysis = { id, created: about.created, missing: found.missing };
    this.unopened = null;
    rememberAnalysis(id);
    for (const file of found.files) page.files.all.set(file.path, { blob: file.blob, from: file.from, added: file.added });
    page.files.count = Math.max(page.files.count, ...found.files.map((file) => file.added));
    page.name = about.name ?? '';
    for (const [key, was] of Object.entries(about.runs ?? {})) {
      let state = null;
      try {
        state = page.runOf(key);
      } catch {
        // A step or command this version of the page does not have.
        continue;
      }
      restoreRun(state, was, (path) => page.files.has(path));
    }
    page.series.choose((about.ticked ?? []).filter((step) => STEPS.some((known) => known.id === step)));
    // An analysis opens on the last step that ran to its end; one in
    // which none has, on what was on the page when it was kept.
    const known = (key) => key === COMMANDS || page.runs.has(key) || STEPS.some((step) => step.id === key);
    const last = lastDone(STEPS, (id) => page.isDone(id));
    if (last) {
      page.current = last;
      page.chose = true;
      page.tab = SUMMED_UP.has(last) ? 'summary' : 'tables';
    } else {
      if (known(about.current)) page.current = about.current;
      page.tab = about.tab ?? 'summary';
    }
    showWritten(page);
  }

  /** Remove the analysis on the page from the storage and from the page. */
  async deleteAnalysis() {
    if (this.page.busy || !this.analysis) return;
    clearTimeout(this.#timer);
    const { id } = this.analysis;
    await this.#whileOpening(async () => {
      this.clear();
      rememberAnalysis(null);
      try {
        await this.kept.remove(id);
        this.notKept = null;
      } catch (error) {
        this.notKept = error?.message || 'it could not be removed';
      }
    });
    await this.#shown();
  }
}
