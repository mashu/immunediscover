// The known alleles of a FASTA file, read as the program reads them.
//
// The page lays a new sequence beside the allele the program compared it
// with, and takes that allele from the file chosen as "Known alleles".
// It must find under a name the sequence the program found there, so it
// follows the program line by line (`load_database`): a line that begins
// with `>` names an allele, by its first word or by the field of that
// word that has the form GENE*ALLELE; the lines that follow are its
// bases, in upper case, without what is blank at their ends; empty lines
// are passed over. A file the program refuses is refused here too: bases
// before the first name, an allele without a name or without bases, and
// a name that stands for two different sequences. An allele that is
// listed twice, name and bases, is one allele.
//
// The cases in tests/data/alleles hold both readers to this. In one
// thing the page takes what the program refuses: a byte-order mark
// before the first name is no letter here. No result of the program can
// come from such a file, so nothing is shown that the program did not
// work out.

import { bytesOf, notRead, sizeOf } from './tables.js';

/** More unpacked bytes than this are not read: the alleles of a locus are a few hundred thousand. */
export const LARGEST_FASTA = 64 * 1024 * 1024;

/** A file that is no database of alleles; the message is the end of a sentence that says why. */
export class FastaRefused extends Error {}

/** What Rust calls ASCII whitespace: a word of a header ends there. */
const WORD_END = /[\t\n\f\r ]/;
/** What is blank at the end of a line of bases. */
const BLANK_END = /\p{White_Space}+$/u;

/**
 * The name of the allele in a header line, as the program takes it
 * (`allele_name_of`): the first word, or, when that word is made of
 * fields separated by `|` (the headers of IMGT/GENE-DB,
 * `M99641|IGHV1-18*01|Homo sapiens|F|...`), the first of its fields that
 * has the form GENE*ALLELE. A header that begins with a blank has no
 * first word, and no name.
 */
export function alleleNameOf(header) {
  const word = header.split(WORD_END)[0];
  if (!word.includes('|')) return word;
  const named = word.split('|').find((field) => {
    const at = field.indexOf('*');
    return at > 0 && at < field.length - 1;
  });
  return named ?? word;
}

/** The lines of a text as the program takes them: ended by a line feed, without the carriage returns of their ends. */
function* linesOf(text) {
  let at = 0;
  while (at < text.length) {
    const end = text.indexOf('\n', at);
    let line = text.slice(at, end < 0 ? text.length : end);
    // One carriage return belongs to the line end, and one more is taken off after it.
    if (end >= 0 && line.endsWith('\r')) line = line.slice(0, -1);
    if (line.endsWith('\r')) line = line.slice(0, -1);
    yield line;
    at = end < 0 ? text.length : end + 1;
  }
}

/** The alleles of the text of a FASTA file by name, in the order of the file: `Map(name -> bases)`. */
export function allelesIn(text) {
  const records = [];
  let number = 0;
  for (const line of linesOf(text)) {
    number += 1;
    if (line.startsWith('>')) records.push({ header: line.slice(1), bases: '' });
    else if (line !== '') {
      const record = records[records.length - 1];
      if (!record) throw new FastaRefused(`line ${number} stands before the first name: a FASTA file begins with a name after '>', followed by its sequence`);
      record.bases += line.replace(BLANK_END, '').replace(/[a-z]+/g, (letters) => letters.toUpperCase());
    }
  }
  const alleles = new Map();
  records.forEach((record, at) => {
    const name = alleleNameOf(record.header);
    if (name === '') throw new FastaRefused(`record ${at + 1} has no name after its '>'`);
    if (record.bases === '') throw new FastaRefused(`the allele ${name} has no sequence`);
    if (alleles.has(name) && alleles.get(name) !== record.bases) throw new FastaRefused(`the name ${name} stands for two different sequences`);
    alleles.set(name, record.bases);
  });
  return alleles;
}

/** The alleles of a FASTA file by name (`allelesIn`), unpacked when it is gzip. Throws `FastaRefused`. */
export async function readFasta(blob) {
  const bytes = await bytesOf(blob, LARGEST_FASTA);
  if (bytes === null) throw new FastaRefused(`it holds more than ${sizeOf(LARGEST_FASTA)}, and the page reads the alleles of a locus, not a genome`);
  let text;
  try {
    text = new TextDecoder('utf-8', { fatal: true }).decode(bytes);
  } catch {
    throw new FastaRefused('it is not text in UTF-8');
  }
  return allelesIn(text);
}

/**
 * The known alleles of a file for the views that lay sequences beside
 * them: `{ alleles, why }`. `alleles` is `null` when the file could not
 * be read or is refused, and `why` is then the sentence that says so.
 */
export async function knownAlleles(name, blob) {
  try {
    return { alleles: await readFasta(blob), why: null };
  } catch (error) {
    const reason = error instanceof FastaRefused ? error.message : `the file ${notRead(error)}`;
    return { alleles: null, why: `The known alleles in ${name} are not shown: ${reason}.` };
  }
}
