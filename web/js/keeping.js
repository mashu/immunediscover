// The analyses kept between visits: keeping the one on the page after
// every change, opening another, beginning a new one and deleting one.
// Where they are kept and how is kept.js; this is what the page does
// with them.
//
// An analysis (state.js) says itself how it is kept: under which name,
// what was kept of it last, and why it could not be. Another one takes
// its place on the page (`#replace`) only when it is there as a whole,
// and when nothing of the one before is lost: what could not be kept is
// asked about first.

import { RENAMED_OPTIONS } from './columns.js';
import { nothing } from './excluded.js';
import { ADDED_BY_HAND, OWN_OF_PAGE } from './files.js';
import { ChangedElsewhere, Kept, filesToKeep, isCopied, isSent, newId, rememberAnalysis } from './kept.js';
import { Screen } from './log.js';
import { STEPS, stepById } from './pipeline.js';
import { lastDone } from './series.js';
import { COMMANDS, SUMMED_UP, isStep, namedFiles } from './state.js';
import { rebuildPlate, showWritten, suggestInputs } from './steps.js';

/** How long after the last change the analysis is kept. */
const KEEP_AFTER = 400;

/** A run of a step or command as an analysis keeps it. */
function keptRun(state) {
  return {
    // A value that was taken away is not written as text: it is named.
    values: state.values, unset: Object.keys(state.values).filter((id) => state.values[id] === undefined), picked: [...state.picked], auto: state.auto,
    status: state.status === 'running' ? 'idle' : state.status,
    // Versions before 0.15.0 kept only the name of the result, as `wrote`.
    seconds: state.seconds, error: state.error, ran: state.ran, produced: state.produced, said: state.said ?? '',
    excluded: state.excluded, sorted: state.sorted, read: state.read, tooFew: state.tooFew ?? null,
  };
}

/** The id of the field of an option in a form: `--min-donors` is `min_donors`. */
const fieldOf = (option) => option.slice(2).replaceAll('-', '_');

/** The fields of options that were renamed (columns.js), by their id before and now. */
const RENAMED_FIELDS = new Map(RENAMED_OPTIONS.map(([old, now]) => [fieldOf(old), fieldOf(now)]));

/**
 * What a form of an earlier version kept by the id of a field (`values`,
 * `auto`), by the ids of now: what was entered for `--case-pattern` is
 * what is entered for `--donor-pattern`, and is not left behind under a
 * name the form no longer has.
 */
export function namedNow(kept) {
  return Object.fromEntries(Object.entries(kept ?? {}).map(([id, value]) => [RENAMED_FIELDS.get(id) ?? id, value]));
}

/**
 * Put a run that an analysis kept (`keptRun`) back into the state of its
 * step or command; `has(path)` says which files the page holds, and
 * `result` is the id of the argument that names the result, `named` the
 * files the page names (`namedFiles`). Rows that could not be sorted by
 * what is excluded are sorted anew.
 */
function restoreRun(state, kept, { has, result, named }) {
  const was = { ...kept, values: namedNow(kept.values), auto: kept.auto && namedNow(kept.auto), unset: kept.unset?.map((id) => RENAMED_FIELDS.get(id) ?? id) };
  Object.assign(state.values, was.values);
  for (const id of was.unset ?? []) state.values[id] = undefined;
  // Versions before 0.15.0 gave the tables beside a result their name
  // without that of the plate. It is no name typed by hand.
  for (const [id, name] of named) if (!(id in (was.auto ?? {})) && state.values[id] === name) state.auto[id] = name;
  Object.assign(state, {
    picked: new Set(was.picked ?? []), auto: { ...state.auto, ...was.auto },
    status: was.status ?? 'idle', seconds: was.seconds ?? null, error: was.error ?? null, ran: was.ran ?? (was.wrote ? { ...was.values, [result]: was.wrote } : null),
    produced: (was.produced ?? []).filter(has), said: was.said ?? '',
    excluded: { ...nothing(), ...was.excluded }, sorted: was.sorted?.error ? null : was.sorted ?? null, read: was.read ?? null, tooFew: was.tooFew ?? null,
  });
  if (state.said) {
    state.screen = new Screen();
    state.screen.write(state.said);
  }
}

/**
 * What was done in an analysis, as text: two texts are the same when
 * keeping the analysis again would change nothing. Which step is shown
 * is no part of it, so that looking at an analysis does not change it.
 */
const doneIn = ({ name, runs, ticked }, files, missing) => JSON.stringify([
  name, runs, ticked, files.map((file) => [file.path, file.added, file.copied]), missing.map((file) => file.path),
]);

export class Keeping {
  #timer = null;
  #all = [];
  #question = null;

  /** `page` is the state of the page, `view` what draws the page (view.js). */
  constructor(page, view) {
    this.page = page;
    this.view = view;
    /** the analyses kept on this computer (kept.js), or null where the browser cannot keep any */
    this.kept = null;
    /** the folder of the server of this page that the analyses are kept in, as it is shown; null when the browser keeps them */
    this.keptIn = null;
    /** why the kept analyses could not be listed or one could not be opened or deleted, or null */
    this.unopened = null;
  }

  /** Keep the analyses in `folder` (kept.js), shown as `shown` when it is a folder of the server; none without a folder. */
  keepIn(folder, shown) {
    this.kept = folder ? new Kept(folder) : null;
    this.keptIn = shown ?? null;
  }

  /** The other analyses that are kept, for the list to open one from. */
  get others() {
    return this.#all.filter((entry) => entry.id !== this.page.analysis.id);
  }

  /**
   * The files that make an analysis, each with whether it is copied. The
   * work files of the program are not part of it (kept.js).
   */
  filesOf(analysis) {
    return filesToKeep([...analysis.files.all].map(([path, file]) => ({ path, ...file })), {
      own: OWN_OF_PAGE,
      // A folder of the server takes every file up to a size; the browser everything the steps wrote, and of what was added the smaller files.
      copied: (file) => (this.keptIn ? isSent(file) : isCopied(file, ADDED_BY_HAND)),
    });
  }

  /** What was set and run in an analysis, as it is now: what changes on the page while it is being written changes nothing of it. */
  #aboutOf(analysis) {
    const { runs, series, name, created, current, tab } = analysis;
    return structuredClone({
      name, created,
      steps: STEPS.filter((step) => analysis.isDone(step.id)).map((step) => step.id),
      runs: Object.fromEntries([...runs].map(([key, state]) => [key, keptRun(state)])),
      ticked: [...series.chosen], current, tab,
    });
  }

  /** Keep the analysis on the page shortly: after the last of several changes, not after each, and not while a step changes it. */
  keepSoon() {
    const { page } = this;
    const { analysis } = page;
    const canKeep = () => page.loading === null && analysis.running === null;
    if (!this.kept || !canKeep()) return;
    clearTimeout(this.#timer);
    this.#timer = setTimeout(() => {
      this.#timer = null;
      if (canKeep()) this.keepNow(analysis);
    }, KEEP_AFTER);
  }

  /** Whether something of the analysis on the page is not kept yet, or could not be. */
  get isWaiting() {
    const { analysis } = this.page;
    return this.#timer !== null || analysis.beingKept || analysis.notKept !== null;
  }

  /** Keep at once what waits to be kept, as it is: a step is about to change it. */
  keepWaiting() {
    if (this.#timer !== null) this.keepNow();
  }

  /**
   * Write an analysis where analyses are kept. One without files is none.
   * What the page does not hold of it stays part of it. Resolves to
   * whether it is kept as it was when this was asked for (`notKept` of
   * the analysis says why not).
   */
  async keepNow(analysis = this.page.analysis) {
    clearTimeout(this.#timer);
    this.#timer = null;
    const files = this.filesOf(analysis);
    if (!this.kept || (analysis.id === null && files.length === 0)) return true;
    if (analysis.id === null) Object.assign(analysis, { id: newId(), created: Date.now() });
    analysis.missing = analysis.missing.filter((file) => !analysis.files.has(file.path));
    const { id, missing } = analysis;
    const about = this.#aboutOf(analysis);
    const done = doneIn(about, files, missing);
    const isAsKept = !analysis.beingKept && analysis.asKept === done;
    if (isAsKept && analysis.notKept === null) return true;
    const said = await analysis.whileKept(async () => {
      this.view.analysis();
      try {
        if (!isAsKept) await this.kept.save(id, about, files, missing);
        return { asKept: done, notKept: null, changedElsewhere: null };
      } catch (error) {
        console.warn('The analysis could not be kept:', error);
        return { notKept: error?.message || 'it could not be written', changedElsewhere: error instanceof ChangedElsewhere ? (error.deleted ? 'deleted' : 'changed') : null };
      }
    });
    // It may have become a new analysis meanwhile (`keepAsNew`): how the old one is kept is then nothing of it.
    if (analysis.id === id) {
      Object.assign(analysis, said);
      if (said.notKept === null && this.page.analysis === analysis) rememberAnalysis(id);
    }
    this.view.analysis();
    return said.notKept === null;
  }

  /**
   * Keep what is on the page as a new analysis, beside the one that was
   * changed elsewhere. Of the files the page does not hold, those that
   * were never copied stay named.
   */
  async keepAsNew() {
    const { page } = this;
    const { analysis } = page;
    if (!this.kept || page.busy || analysis.id === null) return;
    Object.assign(analysis, {
      id: newId(), created: Date.now(), missing: analysis.missing.filter((file) => !file.copied),
      asKept: null, notKept: null, changedElsewhere: null,
    });
    await this.keepNow();
    await this.listOthers();
  }

  /** Look up which analyses are kept, the one worked on last first. */
  async listOthers() {
    this.unopened = null;
    try {
      this.#all = this.kept ? await this.kept.list() : [];
    } catch (error) {
      this.#all = [];
      this.unopened = `The kept analyses could not be listed: ${error?.message || error}.`;
    }
    this.view.analysis();
  }

  /** What would be lost of an analysis if it left the page now, in a sentence, or null. Files that somebody added are still where they came from. */
  #lostOf(analysis) {
    if (analysis.notKept !== null) return `What was done last in this analysis is not kept: ${analysis.notKept.replace(/\.$/, '')}.`;
    const unkept = this.kept ? this.filesOf(analysis).filter((file) => !file.copied && !ADDED_BY_HAND.includes(file.from)) : [];
    if (unkept.length === 0) return null;
    return `What the steps wrote is not all kept: ${unkept.map((file) => file.path).join(', ')} ${unkept.length === 1 ? 'is' : 'are'} on this page alone.`;
  }

  /**
   * What is to be decided before another analysis takes the place of the
   * one on the page: `{ said, goOn(), stay() }`, or null. It is no
   * question any more once the analysis is kept.
   */
  get question() {
    const { analysis } = this.page;
    const lost = this.#question?.analysis === analysis ? this.#lostOf(analysis) : null;
    if (lost === null) return null;
    return {
      said: `${lost} It is gone once another analysis is on the page.`,
      goOn: this.#question.goOn,
      stay: () => {
        this.#question = null;
        this.view.analysis();
      },
    };
  }

  /**
   * Put the analysis that `next(signal)` resolves to in the place of the
   * one on the page, which is kept first. Where something of that one
   * would be lost, it stays, and the box of the analysis asks whether to
   * go on `withoutKeeping` it. `said` says what is being done, `failed`
   * what did not work when `next` ends with an error; `taken()` is called
   * once the other one is on the page, and not when it was given up
   * before. Resolves to whether it is on the page.
   */
  async #replace({ said, failed, next, taken = () => {} }, withoutKeeping = false) {
    const { page, view } = this;
    if (page.busy) return false;
    const { analysis } = page;
    this.unopened = null;
    this.#question = null;
    const loaded = page.whileLoading(said, async (signal) => {
      if (!withoutKeeping) {
        await this.keepNow(analysis);
        if (signal.aborted) return null;
        if (this.#lostOf(analysis) !== null) {
          this.#question = { analysis, goOn: () => this.#replace({ said, failed, next, taken }, true) };
          return null;
        }
      }
      return next(signal);
    });
    view.loading();
    let other = null;
    try {
      other = await loaded;
    } catch (error) {
      this.unopened = `${failed}: ${(error?.message || String(error)).replace(/\.$/, '')}.`;
    }
    if (other !== null) {
      page.put(other);
      taken();
      rememberAnalysis(other.id);
      view.plateName();
    }
    view.all();
    if (other !== null) await this.listOthers();
    return other !== null;
  }

  /** Begin a new analysis. */
  newAnalysis() {
    return this.#replace({ said: 'Keeping this analysis before a new one is begun', failed: 'A new analysis could not be begun', next: async () => this.page.empty() });
  }

  /** Put an analysis that was kept back on the page. */
  openAnalysis(id) {
    const name = this.#all.find((entry) => entry.id === id)?.name;
    let found = null;
    return this.#replace({
      said: name ? `Opening the analysis “${name}”` : 'Opening the analysis',
      failed: 'The analysis could not be opened',
      next: async (signal) => {
        found = await this.kept.read(id, signal);
        if (!found) throw new Error('it is no longer there');
        const analysis = this.#restored(id, found);
        suggestInputs(analysis);
        await rebuildPlate(analysis);
        // Opening an analysis does not change it.
        analysis.asKept = doneIn(this.#aboutOf(analysis), this.filesOf(analysis), analysis.missing);
        return analysis;
      },
      taken: () => this.kept.workOn(id, found),
    });
  }

  /** Delete the analysis on the page, there and where it is kept. */
  async deleteAnalysis() {
    const { analysis } = this.page;
    if (this.page.busy || analysis.id === null) return;
    clearTimeout(this.#timer);
    this.#timer = null;
    // Should it stay on the page after all, it is kept once more.
    analysis.asKept = null;
    await this.#replace({
      said: 'Deleting this analysis',
      failed: 'The analysis could not be deleted',
      next: async () => {
        await this.kept.remove(analysis.id);
        return this.page.empty();
      },
    }, true);
  }

  /** What `read` of kept.js found of the analysis `id`, as an analysis for the page. */
  #restored(id, { about, files, missing }) {
    const analysis = this.page.empty();
    Object.assign(analysis, { id, created: about.created, missing, name: about.name ?? '' });
    for (const file of files) analysis.files.all.set(file.path, { blob: file.blob, from: file.from, added: file.added, run: file.run });
    analysis.files.count = Math.max(analysis.files.count, ...[...files, ...missing].map((file) => file.added));
    for (const [key, was] of Object.entries(about.runs ?? {})) {
      let state = null;
      try {
        state = analysis.runOf(key);
      } catch {
        // A step or command this version of the page does not have.
        continue;
      }
      const step = isStep(key) ? stepById(key) : null;
      restoreRun(state, was, {
        has: (path) => analysis.files.isFrom(path, key),
        result: step ? Object.keys(step.results)[0] : null,
        named: namedFiles(step, analysis.commandOf(key)),
      });
      // Versions before 0.15.0 did not keep which files one run wrote: those the last one left are known.
      for (const path of state.produced) analysis.files.all.get(path).run ??= 0;
    }
    analysis.series.choose((about.ticked ?? []).filter((step) => STEPS.some((known) => known.id === step)));
    // An analysis opens on the last step that ran to its end; one in
    // which none has, on what was on the page when it was kept.
    const known = (key) => key === COMMANDS || analysis.runs.has(key) || STEPS.some((step) => step.id === key);
    const last = lastDone(STEPS, (step) => analysis.isDone(step));
    if (last) {
      analysis.current = last;
      analysis.chose = true;
      analysis.tab = SUMMED_UP.has(last) ? 'summary' : 'tables';
    } else {
      if (known(about.current)) analysis.current = about.current;
      analysis.tab = about.tab ?? 'summary';
    }
    showWritten(analysis);
    return analysis;
  }
}
