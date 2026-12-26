// The names of files as folders and names: `./plate7//alleles.tsv` and
// `plate7/alleles.tsv` are one file. The file system the program sees
// (wasi.js) holds its files by such a name, and so does the page.

/** A path without `.`, `..` and empty parts. */
export function normalized(path) {
  const parts = [];
  for (const part of path.split('/')) {
    if (part === '' || part === '.') continue;
    if (part === '..') parts.pop();
    else parts.push(part);
  }
  return parts.join('/');
}
