// The alleles the page works with when you add none of your own: the
// human IGH alleles of KIARVA. They come with the page (db/kiarva) and
// are files of the page like any other, so a step reads them as it reads
// a FASTA that was added. `manifest.json` in that folder says which
// version they are; the names of the files in the page carry it.

import { kindOf } from './files.js';

/** The folder of the built-in alleles, with its `manifest.json`. */
export const FOLDER = 'db/kiarva';

/** Where a file comes from that the page brought itself. */
export const FROM_DATABASE = 'database';

/**
 * Where a genome comes from that the page offers without holding it: a
 * file on a server, of which a step fetches the stretches it needs.
 */
export const FROM_GENOMES = 'genome';

/** The type of the blob that stands for such a file: its text is the address. */
export const REMOTE = 'application/x-immunediscover-remote';

/**
 * The human genomes the page offers, each as the 2bit file UCSC serves
 * for it. The program knows these files by their names and reads only
 * their regions with immunoglobulin genes.
 */
export const GENOMES = [
  { path: 'hg38.p14.2bit', label: 'GRCh38.p14 (hg38)', url: 'https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/p14/hg38.p14.2bit' },
  { path: 'hs1.2bit', label: 'T2T-CHM13 v2.0 (hs1)', url: 'https://hgdownload.soe.ucsc.edu/goldenPath/hs1/bigZips/hs1.2bit' },
  { path: 'hg19.p13.plusMT.2bit', label: 'GRCh37.p13 (hg19)', url: 'https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/p13.plusMT/hg19.p13.plusMT.2bit' },
];

/** The genomes as files of the page: `[{ path, blob }]`. */
export const genomeFiles = () => GENOMES.map((genome) => ({ path: genome.path, blob: new Blob([genome.url], { type: REMOTE }) }));

export const isGenome = (file) => file?.from === FROM_GENOMES;

/** What the page brought itself: its alleles, and the genomes it offers. */
export const isBuiltIn = (file) => file?.from === FROM_DATABASE || isGenome(file);

/** How a genome of the page is called: "GRCh38.p14 (hg38)". */
export const genomeLabel = (path) => GENOMES.find((genome) => genome.path === path)?.label ?? null;

/** The name a built-in file has in the page: "KIARVA-1.0.0-human-IGHV.fasta". */
export const pathOf = (about, entry) => `${about.name}-${about.data_version}-human-${entry.genes}.fasta`;

/**
 * Fetch the built-in alleles: `{ about, files: [{ path, blob, genes }] }`,
 * where `about` is the manifest. `get` is `fetch`. `null` when the
 * manifest cannot be fetched, and a file that cannot be fetched is left
 * out; the page then works with the files that are added, as it does for
 * other gene types.
 */
export async function loadBuiltIn(get = fetch) {
  let about;
  try {
    const answer = await get(`${FOLDER}/manifest.json`);
    if (!answer.ok) return null;
    about = await answer.json();
  } catch {
    return null;
  }
  const files = await Promise.all(about.files.map(async (entry) => {
    try {
      const answer = await get(`${FOLDER}/${entry.file}`);
      return answer.ok ? { path: pathOf(about, entry), blob: await answer.blob(), genes: entry.genes, alleles: entry.alleles } : null;
    } catch {
      return null;
    }
  }));
  return { about, files: files.filter(Boolean) };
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
  // Only a file of the kind the input reads: reads named "…-IGHV_R1.fastq.gz"
  // are no alleles, and "alleles.fasta" is no table.
  const rightKind = (file) => !input.kinds || input.kinds.includes(kindOf(file.path));
  const yours = files.filter((file) => (file.from === 'you' || file.from === 'example') && rightKind(file));
  const builtIn = files.filter(isBuiltIn);
  // Of the built-in files only one that is named for the input: never
  // "some FASTA".
  return fits(yours, patterns) ?? fits(builtIn, input.builtIn ?? []) ?? null;
}
