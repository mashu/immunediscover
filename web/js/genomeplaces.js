// Where the sequences of a table lie in a genome, from the columns that
// `search genome` writes, and what may be said of a place. A base that
// was not read (an N in the sequence or in the genome) is unknown there:
// neither equal nor different. The program weighs places by the same
// rule (src/align/genome/nearness.rs).

import { isNew } from './platemodel.js';
import { numberOf, records } from './tables.js';

const COLUMNS = ['allele_name', 'nearest_allele', 'db_distance', 'genome', 'genome_chromosome', 'genome_record', 'genome_start', 'genome_end', 'genome_strand', 'genome_distance', 'genome_unread', 'genome_cigar', 'genome_other_chromosome', 'genome_other_position', 'genome_other_distance', 'genome_other_unread'];

/** How many letters of an alignment (`130=1X165=`) are one of `kinds`. */
function lettersOf(cigar, kinds) {
  let letters = 0;
  for (const [, count, kind] of (cigar ?? '').matchAll(/(\d+)([=XMID])/g)) if (kinds.includes(kind)) letters += Number(count);
  return letters;
}

/**
 * The sequences of a table and their places, each sequence once, in
 * however many donors it was found. A table of an earlier version has no
 * columns for the bases that were not read: for the nearest place the
 * alignment tells them, for the other place nothing does.
 */
export function sequencesOf(table) {
  const sequences = new Map();
  for (const row of records(table, COLUMNS)) {
    if (sequences.has(row.allele_name)) continue;
    sequences.set(row.allele_name, {
      name: row.allele_name,
      isNew: isNew(row),
      // Its bases: those the alignment has of the sequence.
      length: lettersOf(row.genome_cigar, '=XMI'),
      genome: row.genome || null,
      chromosome: row.genome_chromosome || null,
      record: row.genome_record || null,
      start: numberOf(row.genome_start),
      end: numberOf(row.genome_end),
      strand: row.genome_strand || '',
      distance: numberOf(row.genome_distance),
      unread: numberOf(row.genome_unread) ?? lettersOf(row.genome_cigar, 'M'),
      other: row.genome_other_position ? {
        chromosome: row.genome_other_chromosome || null,
        position: row.genome_other_position,
        distance: numberOf(row.genome_other_distance),
        unread: numberOf(row.genome_other_unread) ?? 0,
      } : null,
    });
  }
  return [...sequences.values()];
}

/** Whether the genome is known to hold the sequence base for base. */
export const isUnchanged = (sequence) => sequence.distance === 0 && sequence.unread === 0;

/**
 * Whether the place on another chromosome is as near as the first: where
 * the same share of the bases that were read differs.
 */
export function isAsNearElsewhere({ length, distance, unread, other }) {
  if (!other) return false;
  if (unread === other.unread) return distance === other.distance;
  return distance * (length - other.unread) === other.distance * (length - unread);
}

/** What is known of a place: `2 differences, 5 bases not read`. */
export function differencesInWords({ distance, unread }) {
  const differences = `${distance} difference${distance === 1 ? '' : 's'}`;
  return unread > 0 ? `${differences}, ${unread} base${unread === 1 ? '' : 's'} not read` : differences;
}
