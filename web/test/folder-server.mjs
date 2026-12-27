// A server of analyses for the tests of kept.js, in memory.
// `web/test/kept-served.mjs` runs the page's code against the real one.

import { isPlainName } from '../js/kept.js';

/**
 * A server that keeps files as `immunediscover serve --work-dir` does:
 * `ask` answers like `fetch`, `files` are what it holds, by address, and
 * `asked` what it was asked. Each part of an address is decoded once,
 * and a part that is no plain name is refused. Without `compares` it is
 * one of an earlier version: it gives its files no tags, and writes
 * whatever the page says of the file it means to replace.
 */
export function folderServer({ compares = true } = {}) {
  const files = new Map();
  const asked = [];
  const tags = new WeakMap();
  const tagOf = (blob) => {
    if (!tags.has(blob)) tags.set(blob, `"${asked.length}"`);
    return tags.get(blob);
  };
  const answer = (status, body = null, tagged = null) => new Response(body, { status, headers: compares && tagged ? { ETag: tagOf(tagged) } : {} });
  /** Whether what lies at `path` is what `If-Match` and `If-None-Match` say. */
  const isAsSeen = (path, headers) => {
    const tag = files.has(path) ? tagOf(files.get(path)) : null;
    return !('If-Match' in headers && headers['If-Match'] !== tag) && !(headers['If-None-Match'] === '*' && tag !== null);
  };
  const ask = async (address, { method = 'GET', body = null, headers = {} } = {}) => {
    const parts = address.split('/').map(decodeURIComponent);
    const path = parts.join('/');
    asked.push(`${method} ${path}`);
    if (!parts.slice(1, address.endsWith('/') ? -1 : undefined).every(isPlainName)) return answer(400, 'This is no name for a file of an analysis.\n');
    if (method === 'PUT') {
      if (compares && !isAsSeen(path, headers)) return answer(412, 'The file is not the one that was to be replaced.\n');
      files.set(path, body);
      return answer(204, null, Object.keys(headers).length > 0 ? body : null);
    }
    if (method === 'DELETE') {
      for (const name of [...files.keys()]) if (name === path || name.startsWith(`${path}/`)) files.delete(name);
      return answer(204);
    }
    if (path.endsWith('/')) {
      const below = [...files.keys()].filter((name) => name.startsWith(path)).map((name) => name.slice(path.length).split('/')[0]);
      return below.length > 0 || path === 'workdir/' ? answer(200, JSON.stringify([...new Set(below)].sort())) : answer(404);
    }
    return files.has(path) ? answer(200, files.get(path), files.get(path)) : answer(404, 'There is no such file.');
  };
  return { ask, files, asked };
}
