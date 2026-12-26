// The model `discover dgenes` learned, and the D sequences it found: read
// from the tables the command writes. Nothing here needs a page.
//
// The model is a chain: nonamer, spacer, heptamer, the gene, heptamer,
// spacer, nonamer. For every position of a signal part it holds how
// often A, C, G and T stand there; for the gene, how often each base
// occurs anywhere in it and how likely each length is.

import { onePerDonor } from './alleletable.js';
import { isNew } from './platemodel.js';
import { numberOf, records } from './tables.js';

export const BASES = ['A', 'C', 'G', 'T'];

/** The parts of the chain, in the order of a read. */
export const PARTS = [
  { id: 'pre_nonamer', name: 'Nonamer', side: 'before' },
  { id: 'pre_spacer', name: 'Spacer', side: 'before' },
  { id: 'pre_heptamer', name: 'Heptamer', side: 'before' },
  { id: 'gene', name: 'D gene' },
  { id: 'post_heptamer', name: 'Heptamer', side: 'after' },
  { id: 'post_spacer', name: 'Spacer', side: 'after' },
  { id: 'post_nonamer', name: 'Nonamer', side: 'after' },
];
export const SIGNAL_PARTS = PARTS.filter((part) => part.side);

/**
 * The model of a `.model.tsv` table:
 * `{ examples, signals: Map(part -> [[a, c, g, t], …]), gene: [a, c, g, t], lengths: [{ length, probability }] }`,
 * or `null` when the table is not one. `examples` is the number of known
 * genes the model was learned from, each counted once.
 */
export function modelOf(table) {
  const rows = records(table, ['part', 'position', ...BASES, 'probability', 'examples']);
  const signals = new Map();
  let gene = null;
  const lengths = [];
  for (const row of rows) {
    const shares = BASES.map((base) => numberOf(row[base]) ?? 0);
    if (row.part === 'gene') gene = shares;
    else if (row.part === 'gene_length') lengths.push({ length: numberOf(row.position), probability: numberOf(row.probability) ?? 0 });
    else if (SIGNAL_PARTS.some((part) => part.id === row.part)) {
      if (!signals.has(row.part)) signals.set(row.part, []);
      signals.get(row.part)[(numberOf(row.position) ?? 1) - 1] = shares;
    }
  }
  if (!gene || signals.size !== SIGNAL_PARTS.length) return null;
  return { examples: numberOf(rows[0]?.examples), signals, gene, lengths };
}

/**
 * How much a position says, in bits: 2 when one base always stands
 * there, 0 when all four are equally frequent.
 */
export function information(shares) {
  const sum = shares.reduce((total, share) => total + (share > 0 ? share * Math.log2(share) : 0), 0);
  return Math.max(0, 2 + sum);
}

/** The most frequent base at every position of a part. */
export const usual = (positions) => positions.map((shares) => BASES[shares.indexOf(Math.max(...shares))]).join('');

/**
 * The lengths of the known genes, `{ entries, from, to }` with the
 * entries from the shortest to the longest, or `null` without any. The
 * model gives every length it tries a small chance, the same to all;
 * those that a known gene has are above it.
 */
export function knownLengths(lengths) {
  if (lengths.length === 0) return null;
  const least = Math.min(...lengths.map((entry) => entry.probability));
  const above = lengths.filter((entry) => entry.probability > least * (1 + 1e-6));
  const seen = above.length > 0 ? above : lengths;
  const [from, to] = [seen[0].length, seen[seen.length - 1].length];
  return { entries: lengths.filter(({ length }) => length >= from && length <= to), from, to };
}

/** How usual a base is at a position of a signal part: its share there, or `null` for a base that is none of the four. */
export function shareOf(model, part, position, base) {
  const at = BASES.indexOf(base);
  return at < 0 ? null : model.signals.get(part)?.[position]?.[at] ?? null;
}

const medianOf = (numbers) => {
  const sorted = [...numbers].sort((a, b) => a - b);
  if (sorted.length === 0) return null;
  const middle = Math.floor(sorted.length / 2);
  return sorted.length % 2 === 1 ? sorted[middle] : (sorted[middle - 1] + sorted[middle]) / 2;
};

/**
 * A D sequence laid beside a known allele: the bases of the sequence in
 * runs, `{ bases, differs, missing }`. `differs` marks bases the allele
 * does not have at that place; `missing` is a base of the allele the
 * sequence lacks (then `bases` is that base). Takes the two rows that
 * `laidBeside` of align.js gives.
 */
export function besideKnown(alignment) {
  const runs = [];
  for (let column = 0; column < alignment.reference.length; column++) {
    const [known, here] = [alignment.reference[column], alignment.other[column]];
    const missing = here === '-';
    const differs = missing || known !== here;
    const last = runs[runs.length - 1];
    if (last && !differs && !last.differs) last.bases += here;
    else runs.push({ bases: missing ? known : here, differs, missing, known: known === '-' ? null : known });
  }
  return runs;
}

/** In how many bases two sets of signal parts differ, and of how many: `{ differing, of }`. */
export function signalDifferences(flanks, others) {
  let [differing, of] = [0, 0];
  for (const part of SIGNAL_PARTS) {
    const [a, b] = [flanks[part.id] ?? '', others[part.id] ?? ''];
    const length = Math.max(a.length, b.length);
    for (let at = 0; at < length; at++) if (a[at] !== b[at]) differing += 1;
    of += length;
  }
  return { differing, of };
}

/** How many positions the signals of a model have: 56 with two spacers of 12 bases, 11 more for each of 23. */
export const signalPositions = (model) => [...model.signals.values()].reduce((sum, positions) => sum + positions.length, 0);

/**
 * The D sequences of the result table, one entry per sequence:
 * `{ name, isNew, nearest, distance, sequence, donors, reads, perDonor, signals, doubt, flanks }`.
 * `flanks` are the signal parts as most donors show them; `reads`,
 * `signals` (the log-odds of the signals) and `doubt` (about the
 * placement) are medians over the donors; `perDonor` holds the reads of
 * every donor, `[{ label, value }]`. New sequences come first, and those in most donors before others.
 */
export function foundOf(table) {
  const wanted = ['well', 'case', 'allele_name', 'nearest_allele', 'db_distance', 'db_differences', 'named_after_differences', 'sequence', 'count', 'signal_log_odds', 'placement_doubt', ...SIGNAL_PARTS.map((part) => part.id)];
  const found = new Map();
  for (const row of onePerDonor(records(table, wanted).filter((row) => row.allele_name))) {
    let entry = found.get(row.allele_name);
    if (!entry) {
      entry = { name: row.allele_name, isNew: isNew(row), nearest: row.nearest_allele, distance: numberOf(row.db_distance), differences: row.db_differences, namedAfterDifferences: row.named_after_differences, sequence: row.sequence, carriers: new Set(), counts: [], perDonor: [], signals: [], doubts: [], versions: new Map() };
      found.set(row.allele_name, entry);
    }
    entry.carriers.add(row.case);
    entry.counts.push(numberOf(row.count) ?? 0);
    entry.perDonor.push({ label: row.case, value: numberOf(row.count) ?? 0 });
    if (numberOf(row.signal_log_odds) !== null) entry.signals.push(numberOf(row.signal_log_odds));
    if (numberOf(row.placement_doubt) !== null) entry.doubts.push(numberOf(row.placement_doubt));
    const flanks = SIGNAL_PARTS.map((part) => row[part.id] ?? '').join('\t');
    entry.versions.set(flanks, (entry.versions.get(flanks) ?? 0) + 1);
  }
  return [...found.values()].map((entry) => {
    const [flanks] = [...entry.versions].sort((a, b) => b[1] - a[1])[0];
    const parts = flanks.split('\t');
    return {
      name: entry.name, isNew: entry.isNew, nearest: entry.nearest, distance: entry.distance, differences: entry.differences, namedAfterDifferences: entry.namedAfterDifferences, sequence: entry.sequence,
      donors: entry.carriers.size, reads: medianOf(entry.counts), perDonor: entry.perDonor, signals: medianOf(entry.signals), doubt: medianOf(entry.doubts),
      flanks: Object.fromEntries(SIGNAL_PARTS.map((part, at) => [part.id, parts[at]])),
    };
  }).sort((a, b) => Number(b.isNew) - Number(a.isNew) || b.donors - a.donors || a.name.localeCompare(b.name, 'en', { numeric: true }));
}
