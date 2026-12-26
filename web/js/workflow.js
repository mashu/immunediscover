// Running the steps: one step or command, the ticked steps one after the
// other, the rows of a result sorted by what is excluded there, and the
// questions the page asks the program on the side.
//
// All of it is work for one analysis (state.js), the one that was on the
// page when the work began: every method here that waits for the program
// was given that analysis, or takes it at its start, and writes into no
// other.

import { commandFor, nothing, tablesFor, withName, withNames } from './excluded.js';
import { Screen } from './log.js';
import { STEPS, stepById } from './pipeline.js';
import { regionsRead } from './regions.js';
import { LOG_FILE, changesOf, errorSaid, producedBy, shownFirst, writtenAs } from './runs.js';
import { orderOf, takenFrom } from './series.js';
import { commandLine, roleOf } from './spec.js';
import { METRIC_OF_STEP, SUMMED_UP, isStep } from './state.js';
import { heldBackFrom, lateSteps, readNow, rebuildPlate, resultPath, sortedBy, suggestInputs, tooFewOf } from './steps.js';
import { readTable, rowsIn } from './tables.js';

const sleep = (milliseconds) => new Promise((resolve) => setTimeout(resolve, milliseconds));

/** How long to wait before asking again whether the program is free. */
const WAIT = 40;

/** How long after the last change of what is excluded the rows are sorted. */
const SORT_AFTER = 450;

/** The name that the `values` of a run give its result: what the step calls its result, or the first result of a command. */
function resultNamed(command, step, values) {
  const ids = step ? Object.keys(step.results).slice(0, 1) : command.arguments.filter((argument) => roleOf(argument) === 'result').map(({ id }) => id);
  return ids.map((id) => values[id]).find(Boolean) ?? null;
}

/** What the run of a step or command says went wrong, or null when it was stopped. */
export function errorOf(screen, result) {
  if (result.crash === 'stopped') return null;
  // The message of the program, where it wrote one.
  const said = errorSaid(screen.plain());
  if (said !== null) return said;
  if (result.crash) return `The program stopped unexpectedly (${result.crash}). The messages below show how far it came.`;
  return screen.plain().split('\n').filter(Boolean).slice(-3).join('\n');
}

/** The first line of the error of a command the page asked on the side, or the last line it wrote; undefined when it wrote nothing. */
const lastSaid = (screen) => errorSaid(screen.plain())?.split('\n')[0] ?? screen.plain().split('\n').filter(Boolean).at(-1);

export class Workflow {
  /** Raised when the run that is going on is stopped (`AbortController`). */
  #stopped = new AbortController();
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
    // An analysis that comes to the page may have been put away before
    // its rows were sorted, and a table of sorted rows may be removed by hand.
    for (const event of ['analysis', 'change']) page.addEventListener(event, () => this.#sortSoon(page.analysis, 0));
  }

  /** Wait until the program is free: it does one thing at a time. */
  async #free() {
    while (this.engine.running) await sleep(WAIT);
  }

  /** Ask the program something on the side, as soon as it is free. */
  async quietly(args, files, onText = () => {}) {
    await this.#free();
    return this.engine.run(args, files, onText, { quick: true });
  }

  /**
   * Have the program sort the rows of the result of the step `key`: those
   * that are passed on, and those of the donors and alleles excluded
   * there. Does nothing when they are sorted already, or could not be:
   * `sortAgain` tries once more. Broken off with `stop`, they are still
   * to be sorted. Resolves to whether files changed.
   */
  async #sortExcludedOf(analysis, key) {
    const { files } = analysis;
    const state = analysis.runs.get(key);
    if (!state || resultPath(analysis, key) === null) return false;
    const by = sortedBy(analysis, key);
    const before = state.sorted?.files ?? [];
    if (!by) {
      if (!state.sorted) return false;
      for (const path of before) files.all.delete(path);
      state.sorted = null;
      return true;
    }
    const { result, choice, stamp } = by;
    if (state.sorted?.stamp === stamp && (state.sorted.error || files.has(tablesFor(result).includedFile))) return false;
    let sorted;
    state.sorting = true;
    try {
      if (this.page.analysis === analysis && analysis.current === key && analysis.tab === 'excluded') this.view.results();
      sorted = await this.#sortRows(result, files.blob(result), choice);
    } catch (error) {
      sorted = { tables: [], error: error.message };
    } finally {
      state.sorting = false;
    }
    for (const path of before) files.all.delete(path);
    state.sorted = null;
    if (sorted !== null) {
      const { tables, ...found } = sorted;
      files.write(tables, key);
      state.sorted = { stamp, files: tables.map((table) => table.path), ...found };
    }
    return true;
  }

  /**
   * Have the program sort the rows of the table `result` by what is
   * excluded: `{ tables: [{ path, blob }], rows, out, included }`, the
   * tables it wrote and how many rows there are in all, among the
   * excluded and among the included; null when it was stopped. Ends with
   * an error that says why when it could not.
   */
  async #sortRows(result, blob, choice) {
    const screen = new Screen();
    const done = await this.quietly(commandFor(result, choice), new Map([[result, blob]]), (text) => screen.write(text));
    if (done.crash === 'stopped') return null;
    if (done.code !== 0) throw new Error(lastSaid(screen) ?? done.crash ?? 'the program did not say why');
    // The run was given the result alone and no log: what it wrote are the two tables and what belongs to them.
    const tables = changesOf(done).written.filter((file) => file.path !== LOG_FILE);
    // How many rows went where is counted in the tables themselves.
    const rowsOf = async (path) => {
      const table = tables.find((file) => file.path === path);
      return table ? rowsIn(table.blob) : 0;
    };
    const { includedFile, excludedFile } = tablesFor(result);
    const [out, included] = [await rowsOf(excludedFile), await rowsOf(includedFile)];
    return { tables, rows: out + included, out, included };
  }

  /**
   * Sort the rows of every step of `analysis` by what is excluded there,
   * one step after the other, until `stopped` (an `AbortSignal`) is
   * raised. Resolves to whether files changed.
   */
  sortExcluded(analysis = this.page.analysis, stopped = null) {
    this.#sorting = this.#sorting.then(async () => {
      let changed = false;
      for (const step of STEPS) {
        if (stopped?.aborted) break;
        changed = (await this.#sortExcludedOf(analysis, step.id)) || changed;
      }
      return changed;
    });
    return this.#sorting;
  }

  /** Have the rows of `analysis` sorted in `wait` milliseconds, unless this is asked for again before, and show what changed. */
  #sortSoon(analysis, wait) {
    clearTimeout(this.#sortTimer);
    this.#sortTimer = setTimeout(async () => {
      const isShown = () => this.page.analysis === analysis;
      // They are sorted before a step runs, and once a run has ended. An
      // analysis that was put away has them sorted when it is opened again.
      if (analysis.busy || !isShown()) return;
      if (!STEPS.some((step) => sortedBy(analysis, step.id) || analysis.runs.get(step.id)?.sorted)) return;
      const changed = await this.sortExcluded(analysis);
      if (!isShown()) return;
      const { view } = this;
      const anew = suggestInputs(analysis);
      view.steps();
      if (changed || anew) {
        view.files();
        view.step();
      }
      view.excluded();
      this.keeping.keepSoon();
    }, wait);
  }

  /** After a change of what is excluded: show it at once, and have the rows sorted shortly. */
  excludedChanged() {
    const { page, view } = this;
    view.steps();
    view.plate();
    view.excluded();
    this.keeping.keepSoon();
    this.#sortSoon(page.analysis, SORT_AFTER);
  }

  /** Exclude a donor or an allele from what a step passes on (`out`), or bring it back. */
  exclude(key, kind, name, out) {
    const state = this.page.analysis.runOf(key);
    state.excluded = withName(state.excluded, kind, name, out);
    this.excludedChanged();
  }

  /** Exclude several donors or alleles at once, or bring them all back. */
  excludeAll(key, kind, names, out) {
    const state = this.page.analysis.runOf(key);
    state.excluded = withNames(state.excluded, kind, names, out);
    this.excludedChanged();
  }

  /** Bring back everything that is excluded at a step. */
  bringBack(key) {
    this.page.analysis.runOf(key).excluded = nothing();
    this.excludedChanged();
  }

  /** Sort the rows of a step once more, after they could not be sorted. */
  sortAgain(key) {
    this.page.analysis.runOf(key).sorted = null;
    this.excludedChanged();
  }

  /**
   * Run a step or command with what its form is set to. Resolves to
   * `false` when it was not started because the page is of an earlier
   * version than its server has.
   */
  async run(key) {
    if (this.page.busy) return true;
    this.#stopped = new AbortController();
    const { analysis } = this.page;
    const how = await this.#run(analysis, key);
    this.#sortSoon(analysis, 0);
    return how !== 'outdated';
  }

  /**
   * Run `key` on what `analysis` holds. The analysis is marked as running
   * it from the first question to the server until all the run wrote is
   * taken in, and so stays on the page. Resolves to `'ran'`, or to why
   * the run was not started: the server has another version of the page
   * (`'outdated'`), it was stopped before it began (`'stopped'`), or it
   * lacks something it needs (`'lacking'`).
   */
  async #run(analysis, key) {
    try {
      return await analysis.whileRunning(key, () => this.#prepareAndRun(analysis, key, this.#stopped.signal));
    } finally {
      this.view.all();
      analysis.plate.animate = false;
    }
  }

  async #prepareAndRun(analysis, key, stopped) {
    // What was changed just now is kept as it is before the run.
    this.keeping.keepWaiting();
    this.view.all();
    // A tab of an earlier version starts nothing: its program and its code
    // would no longer match what the server hands out (current.js).
    if (this.current && !(await this.current.check())) return 'outdated';
    // What is excluded at the steps before a step is sorted out first: it reads their tables without it.
    clearTimeout(this.#sortTimer);
    if (isStep(key)) await this.sortExcluded(analysis, stopped);
    await this.#free();
    if (stopped.aborted) return 'stopped';
    if (isStep(key)) suggestInputs(analysis);
    const state = analysis.runOf(key);
    const { args, missing } = commandLine(analysis.commandOf(key), state.values);
    if (missing.length > 0) return 'lacking';

    if (isStep(key)) state.read = readNow(analysis, key);
    const given = structuredClone(state.values);
    const took = state.status === 'done' ? state.seconds : null;
    Object.assign(state, { status: 'running', screen: new Screen(), said: '', error: null, produced: [], seconds: null, oneThread: null, tooFew: null });
    analysis.tab = 'messages';
    this.view.all();
    const result = await this.engine.run(args, analysis.files.blobs(), this.#listener(analysis, key));
    await this.#takeResult(analysis, key, result, { given, took });
    // The new result is sorted by what is excluded at this step.
    if (isStep(key)) await this.sortExcluded(analysis, stopped);
    suggestInputs(analysis);
    await rebuildPlate(analysis);
    return 'ran';
  }

  /** What takes the messages of a run of `key`: they are shown as they come, once a frame. */
  #listener(analysis, key) {
    const state = analysis.runOf(key);
    let due = false;
    return (text) => {
      state.screen.write(text);
      state.said += text;
      if (due) return;
      due = true;
      requestAnimationFrame(() => {
        due = false;
        if (analysis.current === key && analysis.tab === 'messages') this.view.messages(state);
      });
    };
  }

  /**
   * Take what a run of `key` left into the analysis: the files, how it ended
   * and what is shown of it. `given` are the values it was run with,
   * `took` the time of its run before, if it had run to its end.
   */
  async #takeResult(analysis, key, result, { given, took }) {
    const { files } = analysis;
    const state = analysis.runOf(key);
    state.seconds = result.seconds;
    // A long run that had to do with one thread says so, with the reason.
    state.oneThread = result.threads === 1 && result.why && result.seconds >= 5 ? result.why : null;
    this.view.threads();
    // What the run leaves: all it wrote when it succeeded, its lines in the log otherwise.
    const changes = changesOf(result);
    for (const path of changes.removed) files.all.delete(path);
    analysis.missing = analysis.missing.filter((file) => !changes.removed.includes(file.path));
    files.write(changes.written, key);
    if (result.code !== 0) {
      state.tooFew = null;
      state.status = result.crash === 'stopped' ? 'idle' : 'failed';
      state.error = errorOf(state.screen, result);
      analysis.tab = 'messages';
      return;
    }
    state.status = 'done';
    state.ran = given;
    const listed = new Set(files.visible().map((file) => file.path));
    const shown = (path) => path !== LOG_FILE && listed.has(path);
    // A step whose result was already there computes nothing: what it
    // wrote before is still what it wrote.
    const wrote = changes.written.map((file) => file.path).filter(shown);
    const own = files.visible().filter((file) => file.from === key && shown(file.path) && !(state.sorted?.files ?? []).includes(file.path)).sort((a, b) => a.added - b.added);
    const writes = resultNamed(analysis.commandOf(key), isStep(key) ? stepById(key) : null, given);
    const among = (paths) => writtenAs(writes, (path) => paths.includes(path));
    const { computed, produced } = producedBy({ wrote, result: among(wrote) ?? among(own.map((file) => file.path)), own });
    state.produced = produced;
    // The time of the run that computed the result stays with the step.
    if (!computed && took !== null) state.seconds = took;
    analysis.shownFile = shownFirst(produced, isStep(key) ? resultPath(analysis, key) : null);
    const summarised = isStep(key) && SUMMED_UP.has(key);
    analysis.tab = summarised ? 'summary' : state.produced.length > 0 ? 'tables' : 'messages';
    if (key in METRIC_OF_STEP) Object.assign(analysis.plate, { metric: METRIC_OF_STEP[key], animate: true });
    state.tooFew = await tooFewOf(analysis, key);
  }

  /** Stop the step or command that is running, and with it the ticked steps after it. */
  stop() {
    this.#stopped.abort();
    this.engine.stop();
  }

  /** Run the ticked steps one after the other; stop at the first that does not end well. */
  async runSeries() {
    const { page } = this;
    if (page.busy) return;
    this.#stopped = new AbortController();
    const { analysis } = page;
    const { series } = analysis;
    await series.run(orderOf(STEPS, series.chosen).map((step) => step.id), async () => {
      // What an earlier ticked step writes is taken from that step, whatever
      // was chosen for it by hand before.
      const before = new Set();
      for (const key of series.order) {
        const step = stepById(key);
        for (const id of Object.keys(step.inputs)) if (takenFrom(step, { id }, before)) analysis.runs.get(key)?.picked.delete(id);
        before.add(key);
      }
      // The page shows the step that runs, as long as the reader stays with the run.
      let shown = null;
      for (const [at, key] of series.order.entries()) {
        series.at = at;
        if (shown === null || analysis.current === shown) analysis.current = key;
        shown = key;
        const how = await this.#run(analysis, key);
        if (how === 'lacking') return { kind: 'lacking', step: key, held: heldBackFrom(analysis, key, commandLine(analysis.commandOf(key), analysis.runOf(key).values).missing) };
        if (how === 'outdated' || how === 'stopped') return { kind: how, step: key };
        const { status, tooFew } = analysis.runOf(key);
        if (status === 'failed') return { kind: 'failed', step: key };
        if (status !== 'done' || this.#stopped.signal.aborted) return { kind: 'stopped', step: key };
        // A step that let too few reads through stops the row: the next steps would work on a remnant.
        if (tooFew) return { kind: 'few', step: key, share: tooFew.share, what: tooFew.what };
      }
      return null;
    });
    this.view.all();
    this.#sortSoon(analysis, 0);
  }

  /** Run the steps that are out of date, one after the other. */
  runLate() {
    const { analysis } = this.page;
    analysis.series.choose(lateSteps(analysis));
    this.runSeries();
  }

  /**
   * The framework and complementarity-determining regions of the alleles of
   * a FASTA file, from the table `fasta regions` writes for it. `null` when
   * the file is not there or the program is busy with a step.
   */
  async regionsOfAlleles(path) {
    const file = path && this.page.analysis.files.all.get(path);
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
