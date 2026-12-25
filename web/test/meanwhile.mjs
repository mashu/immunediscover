// For the tests of what happens at the same time: gates that hold a step
// or a file until the test lets it through, and folders of analyses that
// can be slow, full or gone.

import { Folder } from '../js/kept.js';

/** Until `holds()` does; an error when it does not within ten seconds. */
export async function until(holds) {
  for (let waited = 0; !holds(); waited += 10) {
    if (waited > 10000) throw new Error(`This never came to hold: ${holds}`);
    await new Promise((resolve) => setTimeout(resolve, 10));
  }
}

/** A gate that is closed: `reached` is set once somebody waits at it, and `open()` lets everybody through. */
export function gate() {
  let open;
  const opened = new Promise((resolve) => { open = resolve; });
  const at = { reached: false, open, pass: () => { at.reached = true; return opened; } };
  return at;
}

/**
 * A folder of analyses (kept.js) that does what `inner` does, and asks
 * `on` meanwhile: `{ read(name), write(name), written(name) }`, before a
 * file is read or written and after it was written. Each can take its
 * time, or refuse with an error.
 */
export class Watched extends Folder {
  constructor(inner, on) {
    super();
    this.inner = inner;
    this.on = on;
  }

  names() {
    return this.inner.names();
  }

  async folder(name) {
    return new Watched(await this.inner.folder(name), this.on);
  }

  async read(name) {
    await this.on.read?.(name);
    return this.inner.read(name);
  }

  async write(name, blob) {
    await this.on.write?.(name);
    await this.inner.write(name, blob);
    await this.on.written?.(name);
  }

  remove(name) {
    return this.inner.remove(name);
  }
}
