// The known alleles of a FASTA file, read as the program reads them.
//
// The page lays a new sequence beside the allele the program compared it
// with, and takes that allele from the file chosen as "Known alleles".
// It must find under a name the sequence the program found there, so it
// follows the program line by line (`Lines` in src/io/fasta.rs,
// `load_database` in src/seq/database.rs):
//
// - A line that begins with `>` names an allele, by the first word after
//   it or by the field of that word that has the form GENE*ALLELE. Any
//   other line that holds a `>` is refused, and so are bases before the
//   first name.
// - The lines under a name are its bases, without the blanks around
//   them, in upper case; empty lines are passed over. A carriage return
//   ends a line only together with its line feed: one inside a line is
//   refused. A byte order mark at the start of the file is no part of
//   the first line. A line that is no UTF-8 is refused.
// - Every allele has a name with a gene before its `*`, and a sequence
//   of A, C, G, T and N; every name stands once.
//
// A file the program refuses is refused here, for the same fault. The
// cases in tests/data/alleles hold both readers to this.

import { LineCutter, bytesOf, notRead, sizeOf } from './tables.js';

/** More unpacked bytes than this are not read: the alleles of a locus are a few hundred thousand. */
export const LARGEST_FASTA = 64 * 1024 * 1024;

/** A file that is no database of alleles; the message is the end of a sentence that says why. */
export class FastaRefused extends Error {}

/** What Rust calls ASCII whitespace: a word of a header ends there. */
const WORD_END = /[\t\n\f\r ]/;
/** The same as character codes: blanks around the bases of a line are no bases. */
const BLANKS = new Set([0x09, 0x0a, 0x0c, 0x0d, 0x20]);
const [RETURN, MARK] = [0x0d, 0x3e];
/** What a sequence of a database is written in. */
const BASES = /^[ACGTN]*$/;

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

/**
 * The records of the bytes of a FASTA file, line by line (`LineCutter`):
 * `[{ header, bases, line }]`, `line` the number of the line of the
 * header. Throws `FastaRefused` for a line that is none of a name line,
 * bases of a sequence and an empty line.
 */
function recordsOf(bytes) {
  const records = [];
  const refused = (number, why) => new FastaRefused(`line ${number} ${why}`);
  const lines = new LineCutter((whole, number, ended) => {
    // A carriage return at the end of the last line is taken off as well.
    const line = !ended && whole.code(whole.length - 1) === RETURN ? whole.upTo(whole.length - 1) : whole;
    if (line.find(RETURN) >= 0) throw refused(number, 'holds a carriage return inside it, as the lines of a file that end with carriage returns alone (an old Mac format) do. Save the file with Unix or Windows line ends');
    if (line.code(0) === MARK) {
      records.push({ header: line.piece(1), bases: '', line: number });
      return;
    }
    let [from, to] = [0, line.length];
    while (from < to && BLANKS.has(line.code(from))) from += 1;
    while (to > from && BLANKS.has(line.code(to - 1))) to -= 1;
    if (from === to) return;
    if (line.code(from) === MARK) throw refused(number, "has a blank before its '>'. A name line begins with '>'; read as bases of the allele above it, this one would lose two alleles");
    if (records.length === 0) throw refused(number, "stands before the first name: a FASTA file begins with a name after '>', followed by its sequence");
    const mark = line.find(MARK, from);
    if (mark >= 0 && mark < to) throw refused(number, "has a '>' inside a line of bases. A name begins with '>' at the start of a line of its own");
    records[records.length - 1].bases += line.piece(from, to).replace(/[a-z]+/g, (letters) => letters.toUpperCase());
  }, (number) => refused(number, 'is not text in UTF-8: it holds bytes that are no letters'));
  lines.push(bytes);
  lines.end();
  return records;
}

/** The alleles of the bytes of a FASTA file by name, in the order of the file: `Map(name -> bases)`. */
function allelesOf(bytes) {
  const alleles = new Map();
  const lineOf = new Map();
  for (const { header, bases, line } of recordsOf(bytes)) {
    const name = alleleNameOf(header);
    if (name === '') throw new FastaRefused(`the allele in line ${line} has no name: a name is written directly after the '>'`);
    if (name.startsWith('*')) throw new FastaRefused(`the name ${name} in line ${line} names no gene: nothing stands before its '*'`);
    if (bases === '') throw new FastaRefused(`the allele ${name} in line ${line} has no sequence`);
    if (!BASES.test(bases)) {
      const letters = [...bases];
      const place = letters.findIndex((letter) => !'ACGTN'.includes(letter));
      throw new FastaRefused(`the sequence of the allele ${name} in line ${line} holds '${letters[place]}' (its letter ${place + 1}), which is no base: a sequence is written with A, C, G, T and N`);
    }
    if (alleles.has(name)) {
      const how = alleles.get(name) === bases ? `with the sequence it has in line ${lineOf.get(name)}: a database names every allele once`
        : `for another sequence than in line ${lineOf.get(name)}`;
      throw new FastaRefused(`the name ${name} stands a second time in line ${line}, ${how}`);
    }
    alleles.set(name, bases);
    lineOf.set(name, line);
  }
  return alleles;
}

/** The alleles of the text of a FASTA file by name, in the order of the file: `Map(name -> bases)`. Throws `FastaRefused`. */
export function allelesIn(text) {
  return allelesOf(new TextEncoder().encode(text));
}

/** The alleles of a FASTA file by name (`allelesIn`), unpacked when it is gzip. Throws `FastaRefused`. */
export async function readFasta(blob) {
  const bytes = await bytesOf(blob, LARGEST_FASTA);
  if (bytes === null) throw new FastaRefused(`it holds more than ${sizeOf(LARGEST_FASTA)}, and the page reads the alleles of a locus, not a genome`);
  return allelesOf(bytes);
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
