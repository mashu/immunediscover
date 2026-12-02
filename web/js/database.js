// The alleles the page works with when you add none of your own: the
// human IGH alleles of KIARVA. They come with the page (db/kiarva) and
// are files of the page like any other, so a step reads them as it reads
// a FASTA that was added.

/** What the built-in alleles are, and what using them asks for. */
export const BUILT_IN = {
  name: 'KIARVA',
  what: 'human IGH alleles of KIARVA',
  address: 'https://kiarva.scilifelab.se/',
  licence: 'CC BY-NC 4.0',
  cite: 'Corcoran et al., Immunity 2026',
  folder: 'db/kiarva',
  /** The files as the page lists them, and their names in the folder. */
  files: [
    { path: 'KIARVA-human-IGHV.fasta', source: 'IGHV.fasta', genes: 'IGHV' },
    { path: 'KIARVA-human-IGHD.fasta', source: 'IGHD.fasta', genes: 'IGHD' },
    { path: 'KIARVA-human-IGHJ.fasta', source: 'IGHJ.fasta', genes: 'IGHJ' },
  ],
};

/** Where a file comes from that the page brought itself. */
export const FROM_DATABASE = 'database';

export const isBuiltIn = (file) => file?.from === FROM_DATABASE;

/**
 * Fetch the built-in alleles: `[{ path, blob }]`. `get` is `fetch`. A
 * file that cannot be fetched is left out; the page then works with the
 * files that are added, as it does for other gene types.
 */
export async function loadBuiltIn(get = fetch) {
  const files = await Promise.all(BUILT_IN.files.map(async ({ path, source }) => {
    try {
      const answer = await get(`${BUILT_IN.folder}/${source}`);
      return answer.ok ? { path, blob: await answer.blob() } : null;
    } catch {
      return null;
    }
  }));
  return files.filter(Boolean);
}

/**
 * The file to suggest for an input of a step, among the files of the
 * page (`[{ path, from }]`, newest first).
 *
 * A file of your own comes first: one whose name fits a pattern of the
 * input (`looksLike`, best first), unless its name says it holds other
 * genes (`notLike`). Only when there is none, the built-in alleles for
 * the genes of the input are suggested.
 */
export function suggestionFor(input, files) {
  const patterns = input.looksLike ?? [];
  const other = input.notLike ?? [];
  const fits = (list, tests) => tests
    .map((pattern) => list.find((file) => pattern.test(file.path) && !other.some((not) => not.test(file.path))))
    .find(Boolean);
  const yours = files.filter((file) => file.from === 'you' || file.from === 'example');
  const builtIn = files.filter(isBuiltIn);
  // Of the built-in files only one that is named for the genes: never
  // "some FASTA".
  return fits(yours, patterns) ?? fits(builtIn, input.builtIn ?? []) ?? null;
}
