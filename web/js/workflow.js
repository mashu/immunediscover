// Running the steps: one step or command, the ticked steps one after the
// other, the rows of a result sorted by what is excluded there, and the
// questions the page asks the program on the side.
//
// Two marks of its own, each set and taken off by one method: a run that
// is being prepared (`#starting`, while the rows before it are sorted)
// and the step whose rows are being sorted (`sortingKey`).

import { commandFor, isNothing, nothing, tablesFor, withName, withNames } from './excluded.js';
import { Screen } from './log.js';
import { STEPS, stepById } from './pipeline.js';
import { regionsRead } from './regions.js';
import { LOG_FILE, changesOf, errorSaid, producedBy, shownFirst, writtenAs } from './runs.js';
import { orderOf, takenFrom } from './series.js';
import { commandLine } from './spec.js';
import { METRIC_OF_STEP, SUMMED_UP, isStep } from './state.js';
import { isReady, lateSteps, readNow, rebuildPlate, resultPath, suggestInputs, tooFewOf } from './steps.js';
import { readTable, rowsIn } from './tables.js';

const sleep = (milliseconds) => new Promise((resolve) => setTimeout(resolve, milliseconds));

/** How long after the last change of what is excluded the rows are sorted. */
const SORT_AFTER = 450;

/** What the run of a step or command says went wrong, or null when it was stopped. */
export function errorOf(screen, result) {
  if (result.crash === 'stopped') return null;
  // The message of the program, where it wrote one.
  const said = errorSaid(screen.plain());
  if (said !== null) return said;
  if (result.crash) return `The program stopped unexpectedly (${result.crash}). The messages below show how far it came.`;
  return screen.plain().split('\n').filter(Boolean).slice(-3).join('\n');
}

export class Workflow {
  #starting = false;
  #sortingKey = null;
  #sorting = Promise.resolve(false);
  #sortTimer = null;
  /** Kept per FASTA file: the regions of its alleles, as the program wrote them. */
  #regions = new WeakMap();

  /**
   * `page` is the state of the page, `engine` the program (engine.js),
   * `view` what draws the page (view.js), `keeping` the analyses that
   * are kept (keeping.js) and `current` whether the server still has the
   * version of the page of this tab (current.js; none in the tests).
   */
  constructor(page, engine, view, keeping, current = null) {
    this.page = page;
    this.engine = engine;
    this.view = view;
    this.keeping = keeping;
    this.current = current;
  }

  /** The step whose rows the program is sorting by what is excluded, or null. */
  get sortingKey() {
    return this.#sortingKey;
  }

  /** Ask the program something on the side, as soon as it is free. */
  async quietly(args, files, onText = () => {}) {
    for (;;) {
      while (this.engine.running) await sleep(40);
      try {
        return await this.engine.run(args, files, onText, { quick: true });
      } catch (error) {
        // Another question got in first.
        if (!/already running/.test(error.message)) throw error;
      }
    }
  }

  /**
   * Have the program sort the rows of a step's result: those that are
   * passed on, and those of the donors and alleles excluded there. Does
   * nothing when they are sorted already; resolves to whether files changed.
   */
  async sortExcludedOf(key) {
    const { page } = this;
    const state = page.runs.get(key);
    const result = state ? resultPath(page, key) : null;
    if (!result) return false;
    const choice = state.excluded;
    const before = state.sorted?.files ?? [];
    if (isNothing(choice)) {
      if (!state.sorted) return false;
      for (const path of before) page.files.all.delete(path);
      state.sorted = null;
      return true;
    }
    const stamp = JSON.stringify([result, page.files.all.get(result).added, choice.donors, choice.alleles]);
    if (state.sorted?.stamp === stamp && (state.sorted.error || page.files.has(tablesFor(result).includedFile))) return false;
    const screen = new Screen();
    let done;
    this.#sortingKey = key;
    try {
      if (page.current === key && page.tab === 'excluded') this.view.results();
      done = await this.quietly(commandFor(result, choice), new Map([[result, page.files.blob(result)]]), (text) => screen.write(text));
    } catch (error) {
      done = { code: null, crash: error.message, files: [] };
    } finally {
      this.#sortingKey = null;
    }
    for (const path of before) page.files.all.delete(path);
    if (done.code === 0) {
      // The run was given the result alone and no log: what it wrote are the two tables and what belongs to them.
      const written = changesOf(done).written.filter((file) => file.path !== LOG_FILE);
      for (const file of written) page.files.all.set(file.path, { blob: file.blob, from: key, added: ++page.files.count });
      // How many rows went where is counted in the tables themselves.
      const { includedFile, excludedFile } = tablesFor(result);
      const rowsOf = async (path) => (page.files.has(path) ? rowsIn(page.files.blob(path)) : 0);
      const [out, included] = [await rowsOf(excludedFile), await rowsOf(includedFile)];
      state.sorted = { stamp, files: written.map((file) => file.path), out, included, rows: out + included };
    } else {
      const lines = screen.plain().split('\n').filter(Boolean);
      state.sorted = { stamp, files: [], error: errorSaid(screen.plain())?.split('\n')[0] ?? done.crash ?? lines.at(-1) ?? 'The rows could not be sorted.' };
    }
    return true;
  }

  /** Sort the rows of every step by what is excluded there, one step after the other. Resolves to whether files changed. */
  sortExcluded() {
    this.#sorting = this.#sorting.then(async () => {
      let changed = false;
      for (const step of STEPS) changed = (await this.sortExcludedOf(step.id)) || changed;
      return changed;
    });
    return this.#sorting;
  }

  /** After a change of what is excluded: show it at once, and have the rows sorted shortly. */
  excludedChanged() {
    const { page, view } = this;
    view.steps();
    view.plate();
    view.excluded();
    this.keeping.keepSoon();
    clearTimeout(this.#sortTimer);
    this.#sortTimer = setTimeout(async () => {
      // A step that is running sorts them when it has finished.
      if (page.busy) return;
      const changed = await this.sortExcluded();
      suggestInputs(page);
      view.steps();
      if (changed) {
        view.files();
        view.step();
      }
      view.excluded();
      this.keeping.keepSoon();
    }, SORT_AFTER);
  }

  /** Exclude a donor or an allele from what a step passes on (`out`), or bring it back. */
  exclude(key, kind, name, out) {
    const state = this.page.runOf(key);
    state.excluded = withName(state.excluded, kind, name, out);
    this.excludedChanged();
  }

  /** Exclude several donors or alleles at once, or bring them all back. */
  excludeAll(key, kind, names, out) {
    const state = this.page.runOf(key);
    state.excluded = withNames(state.excluded, kind, names, out);
    this.excludedChanged();
  }

  /** Bring back everything that is excluded at a step. */
  bringBack(key) {
    this.page.runOf(key).excluded = nothing();
    this.excludedChanged();
  }

  /**
   * Whether the server still has the version of the page of this tab. A
   * tab of an earlier version starts nothing: its program and its code
   * would no longer match what the server hands out (current.js).
   */
  async #stillCurrent() {
    if (!this.current) return true;
    this.#starting = true;
    try {
      return await this.current.check();
    } finally {
      this.#starting = false;
    }
  }

  /**
   * Run a step or command with what its form is set to. Resolves to
   * `false` when it was not started because the page is of an earlier
   * version than its server has.
   */
  async run(key) {
    const { page, view } = this;
    if (page.busy || this.#starting) return true;
    if (!(await this.#stillCurrent())) return false;
    const state = page.runOf(key);
    if (isStep(key)) await this.#sortBefore();
    const { args, missing } = commandLine(page.commandOf(key), state.values);
    if (missing.length > 0) return true;
    if (isStep(key)) state.read = readNow(page, key);
    const writes = isStep(key) ? state.values[Object.keys(stepById(key).results)[0]] : null;
    const took = state.status === 'done' ? state.seconds : null;
    Object.assign(state, { status: 'running', screen: new Screen(), said: '', error: null, produced: [], seconds: null, oneThread: null, tooFew: null });
    const result = await this.#runProgram(key, state, args);
    await this.#takeResult(key, state, result, { writes, took });
    // The new result is sorted by what is excluded at this step.
    if (isStep(key)) await this.sortExcluded();
    suggestInputs(page);
    await rebuildPlate(page);
    view.all();
    page.plate.animate = false;
    return true;
  }

  /**
   * Before a step runs, what is excluded at the steps before it is sorted
   * out: the step reads their tables without it.
   */
  async #sortBefore() {
    this.#starting = true;
    try {
      clearTimeout(this.#sortTimer);
      await this.sortExcluded();
    } finally {
      this.#starting = false;
    }
    suggestInputs(this.page);
  }

  /** Run the program for `key`, with the page marked as running it; its messages are shown as they come, once a frame. */
  #runProgram(key, state, args) {
    const { page, view } = this;
    return page.whileRunning(key, () => {
      page.tab = 'messages';
      view.all();
      let due = false;
      return this.engine.run(args, page.files.blobs(), (text) => {
        state.screen.write(text);
        state.said += text;
        if (due) return;
        due = true;
        requestAnimationFrame(() => {
          due = false;
          if (page.current === key && page.tab === 'messages') view.messages(state);
        });
      });
    });
  }

  /**
   * Take what a run of `key` left into the page: the files, how it ended
   * and what is shown of it. `writes` is the result it was asked to
   * write, `took` the time of its run before, if it had run to its end.
   */
  async #takeResult(key, state, result, { writes, took }) {
    const { page } = this;
    state.seconds = result.seconds;
    // A long run that had to do with one thread says so, with the reason.
    state.oneThread = result.threads === 1 && result.why && result.seconds >= 5 ? result.why : null;
    this.view.threads();
    // What the run leaves: all it wrote when it succeeded, its lines in the log otherwise.
    const changes = changesOf(result);
    for (const path of changes.removed) page.files.all.delete(path);
    this.keeping.forgetRemoved(changes.removed);
    for (const file of changes.written) page.files.all.set(file.path, { blob: file.blob, from: file.path === LOG_FILE ? 'log' : key, added: ++page.files.count });
    if (result.code !== 0) {
      state.tooFew = null;
      state.status = result.crash === 'stopped' ? 'idle' : 'failed';
      state.error = errorOf(state.screen, result);
      page.tab = 'messages';
      return;
    }
    state.status = 'done';
    state.wrote = writes;
    const listed = new Set(page.files.visible().map((file) => file.path));
    const shown = (path) => path !== LOG_FILE && listed.has(path);
    // A step whose result was already there computes nothing: what it
    // wrote before is still what it wrote.
    const { computed, produced } = producedBy({
      wrote: changes.written.map((file) => file.path).filter(shown),
      result: writtenAs(writes, shown),
      own: page.files.visible().filter((file) => file.from === key && shown(file.path) && !(state.sorted?.files ?? []).includes(file.path)).sort((a, b) => a.added - b.added).map((file) => file.path),
    });
    state.produced = produced;
    // The time of the run that computed the result stays with the step.
    if (!computed && took !== null) state.seconds = took;
    page.shownFile = shownFirst(produced, isStep(key) ? resultPath(page, key) : null);
    const summarised = isStep(key) && SUMMED_UP.has(key);
    page.tab = summarised ? 'summary' : state.produced.length > 0 ? 'tables' : 'messages';
    if (key in METRIC_OF_STEP) Object.assign(page.plate, { metric: METRIC_OF_STEP[key], animate: true });
    state.tooFew = await tooFewOf(page, key);
  }

  /** Stop the step or command that is running. */
  stop() {
    this.engine.stop();
  }

  /** Run the ticked steps one after the other; stop at the first that does not end well. */
  async runSeries() {
    const { page } = this;
    if (page.busy || page.series.running) return;
    if (!(await this.#stillCurrent())) return;
    const series = page.series;
    await series.run(orderOf(STEPS, series.chosen).map((step) => step.id), async () => {
      // What an earlier ticked step writes is taken from that step, whatever
      // was chosen for it by hand before.
      const before = new Set();
      for (const key of series.order) {
        const step = stepById(key);
        for (const argument of page.commandOf(key).arguments) if (takenFrom(step, argument, before)) page.runOf(key).picked.delete(argument.id);
        before.add(key);
      }
      // The page shows the step that runs, as long as the reader stays with the run.
      let shown = null;
      for (const [at, key] of series.order.entries()) {
        series.at = at;
        // The step takes what the steps before it have just written.
        suggestInputs(page);
        if (!isReady(page, key)) {
          if (page.current === shown) page.current = key;
          return { kind: 'lacking', step: key };
        }
        if (shown === null || page.current === shown) page.current = key;
        shown = key;
        if (!(await this.run(key))) return { kind: 'stopped', step: key };
        const { status, tooFew } = page.runOf(key);
        if (status !== 'done') return { kind: status === 'failed' ? 'failed' : 'stopped', step: key };
        // A step that let too few reads through stops the row: the next steps would work on a remnant.
        if (tooFew) return { kind: 'few', step: key, share: tooFew.share, what: tooFew.what };
      }
      return null;
    });
    this.view.all();
  }

  /** Run the steps that are out of date, one after the other. */
  runLate() {
    this.page.series.choose(lateSteps(this.page));
    this.runSeries();
  }

  /**
   * The framework and complementarity-determining regions of the alleles of
   * a FASTA file, from the table `fasta regions` writes for it. `null` when
   * the file is not there or the program is busy with a step.
   */
  async regionsOfAlleles(path) {
    const file = path && this.page.files.all.get(path);
    if (!file) return null;
    if (this.#regions.has(file.blob)) return this.#regions.get(file.blob);
    if (this.page.busy) return null;
    try {
      const result = await this.quietly(['fasta', 'regions', path, 'regions.tsv', '--no-log'], new Map([[path, file.blob]]));
      const written = result.code === 0 ? result.files.find((entry) => entry.path === 'regions.tsv') : null;
      if (!written) return null;
      const read = regionsRead(await readTable(written.blob));
      this.#regions.set(file.blob, read);
      return read;
    } catch {
      return null;
    }
  }

  /** Ask the program what its steps use when a field is left empty. */
  async learnUsualValues() {
    for (const step of STEPS.filter((s) => s.usualValues)) {
      let text = '';
      const result = await this.engine.run(step.usualValues.command, new Map(), (piece) => { text += piece; }, { quick: true });
      if (result.code !== 0) continue;
      // A table: "option  default  -g V  -g D  -g J", then a row per option.
      const lines = text.split('\n').map((line) => line.trim());
      const head = lines.findIndex((line) => /^option\s/.test(line));
      if (head < 0) continue;
      const columns = lines[head].split(/\s{2,}/).slice(1);
      const rows = new Map();
      for (const line of lines.slice(head + 1)) {
        if (!line.startsWith('--')) break;
        const cells = line.split(/\s+/);
        rows.set(cells[0].slice(2), Object.fromEntries(columns.map((name, i) => [name, cells[i + 1]])));
      }
      this.page.usual.set(step.id, rows);
    }
  }
}
