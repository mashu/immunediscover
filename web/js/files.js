// The files the page works with: those the user added and those the
// steps made. All are blobs; one the user added stays on the disk.

export class Files extends EventTarget {
  constructor() {
    super();
    /** path -> { blob, from, added } ; `from` is "you", "example" or a step id */
    this.all = new Map();
    this.count = 0;
  }

  put(path, blob, from) {
    this.all.set(path, { blob, from, added: ++this.count });
    this.changed();
  }

  putAll(files, from) {
    for (const { path, blob } of files) this.all.set(path, { blob, from, added: ++this.count });
    this.changed();
  }

  remove(path) {
    if (this.all.delete(path)) this.changed();
  }

  has(path) {
    return this.all.has(path);
  }

  blob(path) {
    return this.all.get(path)?.blob;
  }

  /** The files people see: not the intermediate ones of the program. */
  visible() {
    return [...this.all].filter(([path]) => !hidden(path)).map(([path, file]) => ({ path, ...file }));
  }

  /** Everything, as the program gets it. */
  blobs() {
    return new Map([...this.all].map(([path, file]) => [path, file.blob]));
  }

  changed() {
    this.dispatchEvent(new Event('change'));
  }
}

/** Intermediate files of the program live in folders that start with a dot. */
export const hidden = (path) => path.split('/').some((part) => part.startsWith('.'));

/** What kind of file a name suggests. */
export function kindOf(path) {
  const name = path.toLowerCase().replace(/\.gz$/, '');
  if (/\.(fastq|fq)$/.test(name)) return 'reads';
  if (/\.(fasta|fa|fna)$/.test(name)) return 'sequences';
  if (/\.(tsv|txt|csv)$/.test(name)) return 'table';
  if (/\.log$/.test(name)) return 'log';
  if (/\.json$/.test(name)) return 'settings';
  return 'file';
}

/** Offer a blob as a download under a name. */
export function download(name, blob) {
  const link = document.createElement('a');
  link.href = URL.createObjectURL(blob);
  link.download = name.split('/').pop();
  document.body.append(link);
  link.click();
  link.remove();
  setTimeout(() => URL.revokeObjectURL(link.href), 10000);
}
