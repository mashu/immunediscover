// Whether this tab is still the page its server has.
//
// A tab keeps the version of the page it was opened with. When the page
// is updated, the files of that version are gone from the server (the
// copy on the web puts every version in a folder `page-<checksum>/` of
// its own) or replaced (`immunediscover serve` started again with
// another build): a step started in the tab would then fail to start, or
// run the code of one version with the program of another. So before a
// step starts, and when the tab is shown again, the page asks the server
// for the page as it has it now and compares the version named in it
// (`<meta name="immunediscover-page">`, written by `scripts/web-app.sh
// copy` and by `serve`) with its own. When they differ it says so, once,
// and starts nothing more.
//
// The check never holds up work: a page without the note (`web/` as it
// is), a server that does not answer, or one that answers late or with
// something else, counts as the same version.

/** The name of the note that says which version a page is. */
export const NOTE = 'immunediscover-page';

/** How long the server is given to answer, in milliseconds. */
export const PATIENCE = 3000;

/** The version named in the note of a page, or `null`. */
export function versionIn(html) {
  const match = /<meta\s+name="immunediscover-page"\s+content="([^"<>]+)"\s*\/?>/.exec(html);
  return match ? match[1] : null;
}

/**
 * Whether the server still has version `own` of the page: `'same'`,
 * `'other'`, or `'unknown'` when it cannot be told. `ask(signal)` fetches
 * the page as the server has it now; it is given up after `patience`.
 */
export async function compare(own, ask, patience = PATIENCE) {
  if (!own) return 'unknown';
  const giveUp = new AbortController();
  const timer = setTimeout(() => giveUp.abort(), patience);
  try {
    const answer = await ask(giveUp.signal);
    if (!answer.ok) return 'unknown';
    const now = versionIn(await answer.text());
    if (now === null) return 'unknown';
    return now === own ? 'same' : 'other';
  } catch {
    return 'unknown';
  } finally {
    clearTimeout(timer);
  }
}

/** What the tab says when its server has another version of the page. */
export const OUTDATED = 'This page is of an earlier version of immunediscover than its server has now, so no step is started here. Reload the tab; your analysis is kept.';

/**
 * The check as the page makes it. `own` is the version of this tab,
 * `ask` as for `compare`, and `outdated()` is called once, when the
 * server is found to have another version.
 */
export class Current {
  constructor({ own, ask, outdated }) {
    this.own = own;
    this.ask = ask;
    this.outdated = outdated;
    /** Set for good once the server has another version. */
    this.behind = false;
  }

  /** Whether work may start: `false` once the server has another version. */
  async check() {
    if (this.behind) return false;
    if ((await compare(this.own, this.ask)) !== 'other') return true;
    if (!this.behind) {
      this.behind = true;
      this.outdated();
    }
    return false;
  }
}
