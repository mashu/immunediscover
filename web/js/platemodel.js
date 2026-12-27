// What is known about every well of the plate, gathered from the tables
// of the steps that have run.
//
// A well is the row of the index sheet (the first donor row is well 1).
// On the plate the wells are laid out along the rows: wells 1-12 are
// A1-A12, wells 13-24 are B1-B12. A sheet with more than 96 rows fills
// further plates.
//
// A donor may sit in several wells. What a table says of a well goes to
// that well; what it says of a donor without naming a well is true of
// every well of the donor.

import { onePerWell } from './alleletable.js';
import { SHEET_COLUMNS, SheetRefused, isUsed, readSheet } from './sheet.js';
import { RULE, inWords } from './spill.js';
import { notRead, numberOf, records } from './tables.js';

export const ROWS = 8;
export const COLUMNS = 12;
export const WELLS = ROWS * COLUMNS;

/**
 * Where a well lies: plate (0-based), row (0-7), column (0-11), name
 * "C7". Wells are counted from 1: for anything else, `null`.
 */
export function placeOf(well) {
  if (!Number.isInteger(well) || well < 1) return null;
  const index = well - 1;
  const onPlate = index % WELLS;
  const row = Math.floor(onPlate / COLUMNS);
  const column = onPlate % COLUMNS;
  return { plate: Math.floor(index / WELLS), row, column, name: `${'ABCDEFGH'[row]}${column + 1}` };
}

/**
 * The number of the well a cell of a table names, or `null` when it
 * names none: a well is written in digits, and counted from 1.
 */
export function wellOf(cell) {
  if (typeof cell !== 'string' || !/^[0-9]+$/.test(cell)) return null;
  const number = Number(cell);
  return Number.isSafeInteger(number) && number >= 1 ? number : null;
}

/**
 * An index sheet to fill in: the header and one row for every well of a
 * plate, in the order in which the page lays the wells out. The donor of
 * a row is named after its well until it is given its own name; the two
 * indices are left empty.
 */
export function sheetTemplate() {
  const rows = Array.from({ length: WELLS }, (_, i) => `\t\t${placeOf(i + 1).name}`);
  return `${[SHEET_COLUMNS.join('\t'), ...rows].join('\n')}\n`;
}

/**
 * Whether a row of a table of alleles is a sequence that is not in the
 * database. The table says so itself: a sequence of the database has the
 * name of its allele (`nearest_allele`), every other has a name of its
 * own. A name alone says nothing: alleles of the database may end in `_S`
 * and digits too. Nor does a `db_distance` of 0: where the database holds
 * bases of an allele that were not read (N), a sequence that has bases
 * there differs from the allele in nothing the database tells.
 *
 * `search exact` looks for the alleles of the database only, so none of
 * its rows is new (its table has neither column).
 */
export function isNew(record) {
  if (numberOf(record.db_distance) > 0) return true;
  return Boolean(record.nearest_allele) && record.allele_name !== record.nearest_allele;
}

export class PlateModel {
  constructor() {
    /** well number -> what is known about it */
    this.wells = new Map();
    /** donor -> the numbers of its wells, in their order */
    this.wellsOfDonor = new Map();
    /** whether the reads per well are known (`addReadCounts`) */
    this.counted = false;
  }

  well(number, donor) {
    let well = this.wells.get(number);
    if (!well) {
      well = { well: number, place: placeOf(number), donor: null, isPlaced: true };
      this.wells.set(number, well);
    }
    if (donor && !well.donor) {
      well.donor = donor;
      const numbers = [...(this.wellsOfDonor.get(donor) ?? []), number].sort((a, b) => a - b);
      this.wellsOfDonor.set(donor, numbers);
    }
    return well;
  }

  /** The wells of a donor, in their order. */
  wellsOf(donor) {
    return (this.wellsOfDonor.get(donor) ?? []).map((number) => this.wells.get(number));
  }

  /**
   * The wells a row of a table is about: the well it names, or, in a
   * table without wells, every well of its donor.
   */
  wellsOfRow(record) {
    const number = wellOf(record.well);
    return number === null ? this.wellsOf(record.donor) : [this.well(number, record.donor)];
  }

  /**
   * A well as `search exact` names it where it names donors: by its
   * donor, and for a donor that sits in several wells with the well,
   * `D07 (well 31)`. Gives `{ donor, well }`; `well` is `null` when the
   * name does not say which.
   */
  wellNamed(name) {
    if (this.wellsOfDonor.has(name)) return { donor: name, well: null };
    const written = /^([\s\S]*) \(well (\d+)\)$/.exec(name);
    const number = written ? Number(written[2]) : null;
    if (written && this.wells.get(number)?.donor === written[1]) return { donor: written[1], well: number };
    return { donor: name, well: null };
  }

  /**
   * The well that `{ donor, well }` stands for: the well of that number,
   * or, without a number, the only well of the donor. `null` when it
   * cannot be told: the donor has no well, or several.
   */
  wellAt({ donor, well }) {
    if (well !== null && well !== undefined) return this.wells.get(well) ?? null;
    const own = this.wellsOf(donor);
    return own.length === 1 ? own[0] : null;
  }

  /**
   * The reads per well that demultiplexing reports (its table of wells),
   * with the donor and the two indices of each well. The table lists
   * every well of the index sheet; one written by a version before
   * 0.14.0 only those that were given reads.
   */
  addReadCounts(table) {
    for (const record of records(table, ['well', 'donor', 'count', 'mean_length', 'forward_index', 'reverse_index', 'expected_errors_median', 'overlap_differences_mean', 'reads_with_overlap_differences'])) {
      const number = wellOf(record.well);
      if (number === null) continue;
      const well = this.well(number, record.donor);
      well.reads = numberOf(record.count) ?? 0;
      well.readLength = numberOf(record.mean_length);
      // How sure the reads of the well are, and for merged reads how much
      // their two reads differed; null where the table does not say.
      well.readErrors = numberOf(record.expected_errors_median);
      well.overlapDifferences = numberOf(record.overlap_differences_mean);
      well.differingReads = numberOf(record.reads_with_overlap_differences);
      well.forward ??= record.forward_index || null;
      well.reverse ??= record.reverse_index || null;
    }
    this.counted = true;
  }

  /**
   * The index sheet the reads were split by (the rows of `sheet.js`):
   * every row with indices is a well in use, at the place of its row,
   * and one that a table of wells of an earlier version does not list
   * was given no read. A row without indices is no well.
   *
   * Read after the table of wells, which says what the program made of
   * the sheet it was given. A sheet that names another donor or other
   * indices for a well of that table is not the sheet the reads were
   * split by: nothing is taken from it, and the first such well is
   * returned as `{ well, row }` (`row` is `null` when the sheet has no
   * row for it). Returns `null` for a sheet that fits.
   */
  addIndexSheet(rows) {
    for (const well of this.wells.values()) {
      const row = rows[well.well - 1];
      const fits = row !== undefined && isUsed(row)
        && (well.donor === null || well.donor === row.donor)
        && (!well.forward || well.forward === row.forward)
        && (!well.reverse || well.reverse === row.reverse);
      if (!fits) return { well, row: row ?? null };
    }
    rows.forEach((row, at) => {
      if (!isUsed(row)) return;
      const well = this.well(at + 1, row.donor);
      well.forward = row.forward;
      well.reverse = row.reverse;
      if (this.counted) well.reads ??= 0;
    });
    return null;
  }

  /**
   * The two indices of the wells that other tables have placed, from an
   * index sheet that was chosen but not run here (the plate was split
   * into donors elsewhere). No well is added, and a row of the sheet is
   * only believed where it names the donor the well holds.
   */
  addIndices(rows) {
    rows.forEach((row, at) => {
      const well = this.wells.get(at + 1);
      if (!well || !well.isPlaced || !isUsed(row) || well.forward || well.reverse || (well.donor && well.donor !== row.donor)) return;
      well.forward = row.forward;
      well.reverse = row.reverse;
    });
  }

  /**
   * A table of alleles per donor (`search exact`, `discover alleles`):
   * kept per well under `key` ("known" or "found").
   */
  addAlleles(key, table) {
    const wanted = [
      'well', 'donor', 'gene', 'allele_name', 'nearest_allele', 'db_distance', 'count', 'ratio',
      'donors_seen', 'evidence', 'expected_errors_median', 'flank_index',
      // Whether the donor may hold reads of another well (`search exact`).
      'allele_few_reads', 'spill_from', 'spill_from_count',
      'donor_alleles_few_reads', 'donor_spill_log10_ratio', 'donor_possible_spill', 'donor_spill_from', 'donor_spill_alleles',
      // In its place in results of version 0.13 and before.
      'plate_alleles_few_reads_limit',
    ];
    for (const well of this.wells.values()) {
      delete well[key];
      if (key === 'known') delete well.spill;
    }
    for (const record of onePerWell(records(table, wanted))) {
      for (const well of this.wellsOfRow(record)) {
        (well[key] ??= []).push({
          gene: record.gene,
          allele: record.allele_name,
          nearest: record.nearest_allele,
          distance: numberOf(record.db_distance),
          reads: numberOf(record.count),
          ratio: numberOf(record.ratio),
          donors: numberOf(record.donors_seen),
          evidence: numberOf(record.evidence),
          expectedErrors: numberOf(record.expected_errors_median),
          isNew: isNew(record),
          // One of the donor's alleles with few reads, and the well that
          // may have given it, as the table names it, with its reads there.
          fewReads: record.allele_few_reads === 'true',
          spillFrom: record.spill_from || null,
          spillFromReads: numberOf(record.spill_from_count),
        });
        // What the program made of the well: its alleles with few reads
        // (also those that are not reported), and the wells they may come
        // from, as the table names them (`wellNamed`), the likeliest first.
        if (key === 'known' && record.donor_alleles_few_reads !== undefined && !well.spill) {
          const donors = (record.donor_spill_from ?? '').split(';').filter(Boolean);
          const alleles = (record.donor_spill_alleles ?? '').split(';').map(numberOf);
          well.spill = {
            few: numberOf(record.donor_alleles_few_reads) ?? 0,
            // How many times likelier the well is with reads of the likeliest
            // other well than without, as a power of ten; null where no
            // other well could bring anything.
            ratio: numberOf(record.donor_spill_log10_ratio),
            // The result was made by the rule of version 0.13 and before: a
            // donor was marked above this many alleles with few reads.
            older: record.donor_spill_log10_ratio === undefined ? { limit: numberOf(record.plate_alleles_few_reads_limit) } : null,
            possible: record.donor_possible_spill === 'true',
            from: donors.map((donor, at) => ({ donor, alleles: alleles[at] ?? 0 })),
          };
        }
      }
    }
    if (key === 'known') this.countSpill();
  }

  /**
   * The reads that may have gone from one well into another, as the
   * program put them down: in a marked well, the reads of every allele
   * with few reads for which it names a well of origin.
   *
   * A marked well gets `took = { reads, alleles }`, and the well of
   * origin `gave = { reads, alleles, into: [{ well, donor, reads, alleles }] }`.
   * With the table the marks rest on (`addSpillEvidence`) the alleles
   * that are not reported are counted too; without it, the reported ones.
   */
  countSpill() {
    for (const well of this.wells.values()) {
      delete well.gave;
      delete well.took;
    }
    for (const well of this.wells.values()) {
      if (!well.spill?.possible) continue;
      const alleles = well.spill.rests
        ? well.spill.rests.flatMap((rest) => rest.others.filter((other) => other.named).map((other) => ({ origin: this.wellAt(other), reads: rest.reads ?? 0 })))
        : (well.known ?? []).filter((allele) => allele.spillFrom).map((allele) => ({ origin: this.wellAt(this.wellNamed(allele.spillFrom)), reads: allele.reads ?? 0 }));
      well.took = { reads: 0, alleles: 0 };
      for (const { origin, reads } of alleles) {
        well.took.reads += reads;
        well.took.alleles += 1;
        if (!origin) continue;
        origin.gave ??= { reads: 0, alleles: 0, into: [] };
        origin.gave.reads += reads;
        origin.gave.alleles += 1;
        let into = origin.gave.into.find((entry) => entry.well === well.well);
        if (!into) origin.gave.into.push(into = { well: well.well, donor: well.donor, reads: 0, alleles: 0 });
        into.reads += reads;
        into.alleles += 1;
      }
    }
  }

  /**
   * What the marks of possible spill-over rest on (`search exact
   * --spill-output`): for every allele with few reads of a well, the
   * wells of other donors that carry it as a main allele, with its reads
   * and its share of the reads here and there. Read after the alleles of
   * the step.
   */
  addSpillEvidence(table) {
    const wanted = ['well', 'donor', 'gene', 'allele_name', 'count', 'ratio', 'reads_share', 'reported', 'other_well', 'other_donor', 'other_count', 'other_reads_share', 'share_times', 'is_spill_from', 'other_foreign_alleles', 'other_foreign_alleles_found', 'few_reads_elsewhere', 'other_log10_ratio'];
    for (const well of this.wells.values()) if (well.spill) delete well.spill.rests;
    for (const record of records(table, wanted)) {
      const number = wellOf(record.well);
      // No well is made for a row: the alleles of the step say which wells there are.
      const wells = number === null ? this.wellsOf(record.donor) : [this.wells.get(number)];
      for (const well of wells) {
        if (!well?.spill) continue;
        well.spill.rests ??= [];
        let allele = well.spill.rests.at(-1);
        if (allele?.allele !== record.allele_name) {
          allele = {
            gene: record.gene, allele: record.allele_name, reads: numberOf(record.count), ratio: numberOf(record.ratio),
            share: numberOf(record.reads_share), reported: record.reported === 'true',
            // How often a well shows the allele in few reads for reasons of its own.
            elsewhere: numberOf(record.few_reads_elsewhere), others: [],
          };
          well.spill.rests.push(allele);
        }
        if (record.other_donor) {
          allele.others.push({
            // The other well: its donor, and its number where the table says it.
            donor: record.other_donor, well: wellOf(record.other_well),
            reads: numberOf(record.other_count), share: numberOf(record.other_reads_share),
            times: numberOf(record.share_times), named: record.is_spill_from === 'true',
            // The alleles the reads of that well would bring here, and how many of them are here.
            foreign: numberOf(record.other_foreign_alleles), found: numberOf(record.other_foreign_alleles_found),
            // How many times likelier the well is with reads of that well than without, as a power of ten.
            ratio: numberOf(record.other_log10_ratio),
          });
        }
      }
    }
    this.countSpill();
  }

  /** Genotypes per donor and gene (`analyze genotype`): those of a donor stand in each of its wells. */
  addGenotypes(table) {
    for (const well of this.wells.values()) delete well.genotypes;
    for (const record of records(table, ['donor', 'gene', 'genotype', 'allele_1', 'allele_2'])) {
      // A donor no other table has placed is drawn in the next free
      // place: which well it sits in is not known.
      if (!this.wellsOfDonor.has(record.donor)) {
        let number = 1;
        while (this.wells.has(number)) number += 1;
        this.well(number, record.donor).isPlaced = false;
      }
      for (const well of this.wellsOf(record.donor)) {
        (well.genotypes ??= []).push({
          gene: record.gene,
          genotype: record.genotype,
          alleles: [record.allele_1, record.allele_2].filter(Boolean),
        });
      }
    }
  }

  /** How many plates the wells fill. */
  plates() {
    let last = 0;
    for (const number of this.wells.keys()) last = Math.max(last, number);
    return Math.max(1, Math.ceil(last / WELLS));
  }
}

/**
 * The plate from what the steps wrote. `parts` holds what there is, each
 * a table that was read (`tables.js`) unless said otherwise:
 *
 *   wells      the table of wells of "Split reads into donors"
 *   sheet      `{ name, blob }`: the index sheet the reads were split by
 *   indices    `{ name, blob }`: an index sheet that was chosen but not
 *              run here
 *   known      the alleles of `search exact`, with `rests`, the table its
 *              marks of possible spill-over rest on
 *   found      the alleles of `discover alleles`, or of a table of
 *              alleles from elsewhere
 *   genotypes  the genotypes of `analyze genotype`
 *
 * Gives `{ model, notes }`. A note is a sentence for the reader about a
 * part that could not be used: the plate shows the other parts, and says
 * what it left out.
 */
export async function plateFrom(parts) {
  const model = new PlateModel();
  const notes = [];
  const rowsOf = async ({ name, blob }) => {
    try {
      return await readSheet(blob);
    } catch (error) {
      notes.push(error instanceof SheetRefused
        ? `The index sheet ${name} is not shown on the plate: ${error.message}.`
        : `The index sheet ${name} ${notRead(error)}, and is not shown on the plate.`);
      return null;
    }
  };
  if (parts.wells) model.addReadCounts(parts.wells);
  const sheet = parts.sheet ? await rowsOf(parts.sheet) : null;
  if (sheet) {
    const clash = model.addIndexSheet(sheet);
    if (clash) {
      const { well, row } = clash;
      const inSheet = row === null ? `the sheet has ${sheet.length === 1 ? 'one row' : `${sheet.length} rows`}`
        : !isUsed(row) ? 'its row of the sheet has no indices'
          : row.donor !== well.donor ? `its row of the sheet names ${row.donor}`
            : `its row of the sheet has the indices ${row.forward} and ${row.reverse}`;
      const split = `${well.donor ?? 'a donor'}${well.forward && well.reverse ? `, with the indices ${well.forward} and ${well.reverse}` : ''}`;
      notes.push(`The index sheet ${parts.sheet.name} is not the sheet the reads were split by: well ${well.well} was given the reads of ${split}, and ${inSheet}. The plate shows the wells that were given reads. Split the reads into donors again to see the wells of this sheet.`);
    }
  }
  if (parts.known) {
    model.addAlleles('known', parts.known);
    if (parts.rests) model.addSpillEvidence(parts.rests);
  }
  if (parts.found) model.addAlleles('found', parts.found);
  if (parts.genotypes) model.addGenotypes(parts.genotypes);
  const indices = parts.indices ? await rowsOf(parts.indices) : null;
  if (indices) model.addIndices(indices);
  // The wells that give and take reads are told by the wells of all tables.
  model.countSpill();
  return { model, notes };
}

const sum = (list, value) => list.reduce((total, item) => total + (value(item) ?? 0), 0);
const median = (numbers) => {
  const sorted = numbers.filter((n) => n !== null && n !== undefined).sort((a, b) => a - b);
  if (sorted.length === 0) return null;
  const middle = Math.floor(sorted.length / 2);
  return sorted.length % 2 ? sorted[middle] : (sorted[middle - 1] + sorted[middle]) / 2;
};

/**
 * The statistics a plate can be coloured by. Each has a `value(well)`,
 * which is `null` where nothing is known, and says from which step it
 * comes.
 *
 * `better` says which end of a measure is the good one, `'high'` or
 * `'low'`: its wells are coloured from red (the poor end) to blue (the
 * good end), pale where a well is like the others. A measure without
 * it only says how much there is, in one colour. `counts` marks a
 * count of reads, which can be shown on a logarithmic scale; `poor`,
 * an amount of which more is worse.
 */
export const METRICS = [
  {
    id: 'reads', label: 'Reads', from: 'demultiplex', unit: 'reads', better: 'high', counts: true,
    explain: 'Reads given to the well when the plate was split into donors.',
    value: (well) => well.reads ?? null,
  },
  {
    id: 'readErrors', label: 'Expected errors per read', from: 'demultiplex', unit: 'expected errors per read',
    explain: 'The median over the reads given to the well. The expected errors of a read are the sum, over its bases, of the probability that the base is wrong, which the sequencer gives as its quality. Higher means poorer reads: a well that stands out against its neighbours was read worse than they were.',
    digits: 2, better: 'low',
    value: (well) => well.readErrors ?? null,
  },
  {
    id: 'overlapDifferences', label: 'Differing bases in the overlap', from: 'demultiplex', unit: 'differing bases per read',
    explain: 'For reads merged from pairs: the mean number of bases on which the two reads of a pair differed where they overlap. Every such base is a reading error of one of the two reads. A well with clearly more than the others holds reads that were read worse, or fragments of another length. Known when the pairs were merged by this page or this program.',
    digits: 2, better: 'low',
    value: (well) => well.overlapDifferences ?? null,
  },
  {
    id: 'differingReads', label: 'Reads with a differing base', from: 'demultiplex', unit: '% of the reads',
    explain: 'For reads merged from pairs: the share of the reads of the well whose two reads differed at one base or more of their overlap.',
    digits: 1, better: 'low',
    value: (well) => (well.differingReads === null || well.differingReads === undefined || !(well.reads > 0) ? null : (100 * well.differingReads) / well.reads),
  },
  {
    id: 'known', label: 'Known alleles', from: 'exact', unit: 'alleles',
    explain: 'Alleles of the database found in the donor.',
    value: (well) => (well.known ? well.known.length : null),
  },
  {
    id: 'few', label: 'Alleles with few reads', from: 'exact', unit: 'alleles with few reads', better: 'low',
    explain: `An allele has few reads in a donor when it has at least ${inWords(RULE.reads)} reads and less than ${inWords(RULE.few)} the reads of the main allele of its gene there. The wells are coloured by how many such alleles the donor has, counting those with too few reads to be reported. A handful is usual. When most of the alleles of one other well are among them, reads of that well may have ended up in this one.`,
    value: (well) => (well.spill ? well.spill.few : null),
  },
  {
    id: 'spill', label: 'Possible spill-over', from: 'exact', unit: 'reads in other wells', counts: true, poor: true,
    explain: 'Reads that may have gone from a well into others. A well is coloured by the reads, in the marked wells, of the alleles that are put down to it: alleles with few reads there that this well carries as main alleles. An arrow leads from it to every well that may hold its reads. The number on a marked well counts its alleles with few reads.',
    // Known for the wells the reads may come from and for the marked wells, which gave none.
    value: (well) => well.gave?.reads ?? (well.spill?.possible ? 0 : null),
  },
  {
    id: 'new', label: 'New sequences', from: 'alleles', unit: 'new sequences',
    explain: 'Sequences reported for the donor that are not in the database.',
    value: (well) => (well.found ? well.found.filter((a) => a.isNew).length : null),
  },
  {
    id: 'found', label: 'Alleles found', from: 'alleles', unit: 'alleles',
    explain: 'All sequences reported for the donor by discovery, known and new.',
    value: (well) => (well.found ? well.found.length : null),
  },
  {
    id: 'errors', label: 'Read quality of the alleles', from: 'alleles', unit: 'expected errors per read',
    explain: 'Expected errors per read, the median over the alleles of the donor: how sure the reads are that the alleles were found in. The expected errors of a read are the sum, over its bases, of the probability that the base is wrong, which the sequencer gives as its quality. Higher means poorer reads.',
    digits: 2, better: 'low',
    value: (well) => median((well.found ?? well.known ?? []).map((a) => a.expectedErrors)),
  },
  {
    id: 'heterozygous', label: 'Heterozygous genes', from: 'genotype', unit: 'heterozygous genes',
    explain: 'Genes for which the donor carries two different alleles, as the step "Genotype donors" found them.',
    value: (well) => (well.genotypes ? well.genotypes.filter((g) => g.genotype === 'heterozygous').length : null),
  },
];

/**
 * How the wells of a plate are coloured by a measure. `values` are
 * those of the wells; `log` asks for a logarithmic scale, which a count
 * of reads has.
 *
 * A measure with a good and a bad end is held against the usual well:
 * `{ sides: true, low, middle, high, at(value) }`, where `middle` is
 * the median, and `at` runs from -1 (the poor end) over 0 (the median)
 * to 1 (the good end). Each side reaches to the farthest well, and at
 * least to half the median away from it, so that wells that are all
 * alike stay pale. On a logarithmic scale the sides reach to the
 * farthest well by factor, at least to a factor of two.
 *
 * Any other measure says how much there is:
 * `{ sides: false, low: 0, high, at(value) }`, from 0 (none) to 1 (the
 * most on the plate).
 */
export function scaleOf(metric, values, { log = false } = {}) {
  const known = values.filter((value) => value !== null && value !== undefined);
  const highest = Math.max(0, ...known);
  const byFactor = log && Boolean(metric.counts);
  if (!metric.better) {
    const at = (value) => {
      if (!(value > 0) || !(highest > 0)) return 0;
      return byFactor ? Math.log1p(value) / Math.log1p(highest) : value / highest;
    };
    return { sides: false, log: byFactor, low: 0, high: highest, at };
  }
  const middle = median(known) ?? 0;
  const lowest = known.length > 0 ? Math.min(...known) : 0;
  const good = metric.better === 'high' ? 1 : -1;
  const clamped = (number) => Math.max(-1, Math.min(1, number));
  if (byFactor && middle > 0) {
    const positive = known.filter((value) => value > 0);
    const down = Math.max(2, middle / Math.min(middle, ...positive));
    const up = Math.max(2, highest / middle);
    const at = (value) => {
      if (!(value > 0)) return -good;
      const steps = Math.log(value / middle);
      return good * clamped(steps / Math.log(steps < 0 ? down : up));
    };
    return { sides: true, log: true, low: middle / down, middle, high: middle * up, at };
  }
  const down = Math.min(middle, Math.max(middle - lowest, middle / 2)) || 1;
  const up = Math.max(highest - middle, middle / 2) || 1;
  const at = (value) => good * clamped((value - middle) / (value < middle ? down : up));
  return { sides: true, log: false, low: middle - (middle > 0 ? down : 0), middle, high: middle + up, at };
}

/** The metrics for which at least one well has a value. */
export function availableMetrics(model) {
  const wells = [...model.wells.values()];
  return METRICS.filter((metric) => wells.some((well) => metric.value(well) !== null));
}

/** Totals over the plate, for the line above it. */
export function totals(model) {
  const wells = [...model.wells.values()];
  const withReads = wells.filter((well) => (well.reads ?? 0) > 0);
  const typical = median(withReads.map((well) => well.reads));
  return {
    wells: wells.length,
    reads: sum(wells, (well) => well.reads),
    empty: wells.filter((well) => well.reads === 0).length,
    // As the program does: less than a tenth of the usual number of reads.
    low: typical === null ? [] : withReads.filter((well) => well.reads < typical / 10),
    typical,
  };
}
